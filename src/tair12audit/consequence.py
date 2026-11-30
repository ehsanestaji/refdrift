"""SNP consequence re-annotation: 1001 Genomes SNPs under Araport11/TAIR10 vs TAIR12/Col-CC.v2."""

from __future__ import annotations

import bisect
import gzip
import json
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.coordinates import sample_1001g_snps
from tair12audit.history import _extract_agi_from_attrs
from tair12audit.liftcheck import ChainIndex, load_fasta, revcomp
from tair12audit.stats import wilson_ci

_COMP = str.maketrans("ACGTN", "TGCAN")
_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AA[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}

# Most severe first (VEP-style "most severe consequence" across overlapping transcripts).
SEVERITY = (
    "stop_or_start_change",
    "splice_site",
    "missense",
    "synonymous",
    "utr",
    "noncoding_exon",
    "intron",
    "intergenic",
)
PROTEIN_ALTERING = {"stop_or_start_change", "splice_site", "missense"}


@dataclass
class Transcript:
    agi: str
    strand: str
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)
    phase: int = 0
    cds_phases: dict[tuple[int, int], int] = field(default_factory=dict)

    @property
    def span(self) -> tuple[int, int]:
        ivs = self.exons or self.cds
        return min(s for s, _ in ivs), max(e for _, e in ivs)


def parse_transcripts(gff_path: Path) -> dict[str, list[Transcript]]:
    """Parse nuclear transcripts (exons, CDS, first-CDS phase) keyed by normalized chromosome."""
    id_to_agi: dict[str, str] = {}
    by_parent: dict[str, Transcript] = {}
    chrom_of: dict[str, str] = {}
    with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ch = normalize_nuclear_chrom(parts[0])
            if ch is None:
                continue
            ftype, s, e, strand, phase, attr_str = (
                parts[2],
                int(parts[3]),
                int(parts[4]),
                parts[6],
                parts[7],
                parts[8],
            )
            attrs = dict(kv.split("=", 1) for kv in attr_str.split(";") if "=" in kv)
            parent = (attrs.get("Parent") or "").split(",")[0]
            agi = id_to_agi.get(parent) or _extract_agi_from_attrs(attrs)
            if attrs.get("ID") and agi:
                id_to_agi[attrs["ID"]] = agi
            if ftype not in {"exon", "CDS"} or not parent or not agi:
                continue
            tx = by_parent.setdefault(parent, Transcript(agi=agi, strand=strand))
            chrom_of[parent] = ch
            if ftype == "exon":
                tx.exons.append((s, e))
            else:
                tx.cds.append((s, e))
                tx.cds_phases[(s, e)] = int(phase) if phase.isdigit() else 0
    out: dict[str, list[Transcript]] = defaultdict(list)
    for pid, tx in by_parent.items():
        tx.exons = sorted(set(tx.exons))
        tx.cds = sorted(set(tx.cds))
        if tx.cds:
            first = tx.cds[0] if tx.strand == "+" else tx.cds[-1]
            tx.phase = tx.cds_phases.get(first, 0)
        out[chrom_of[pid]].append(tx)
    for ch in out:
        out[ch].sort(key=lambda t: t.span[0])
    return dict(out)


class TranscriptIndex:
    def __init__(self, txs: dict[str, list[Transcript]]) -> None:
        self.txs = txs
        self.starts = {ch: [t.span[0] for t in lst] for ch, lst in txs.items()}
        self.maxlen = {
            ch: max((t.span[1] - t.span[0] for t in lst), default=0) for ch, lst in txs.items()
        }

    def overlapping(self, ch: str, pos1: int) -> list[Transcript]:
        if ch not in self.txs:
            return []
        hi = bisect.bisect_right(self.starts[ch], pos1)
        lo = bisect.bisect_left(self.starts[ch], pos1 - self.maxlen[ch])
        return [t for t in self.txs[ch][lo:hi] if t.span[0] <= pos1 <= t.span[1]]


def _coding_consequence(tx: Transcript, seq: str, pos1: int, alt: str) -> str:
    segs = tx.cds if tx.strand == "+" else sorted(tx.cds, key=lambda iv: -iv[1])
    offset = 0
    for s, e in segs:
        if s <= pos1 <= e:
            offset += (pos1 - s) if tx.strand == "+" else (e - pos1)
            break
        offset += e - s + 1
    offset -= tx.phase
    if offset < 0:
        return "utr"
    cidx = offset // 3
    genomic: list[int] = []
    for want in range(cidx * 3, cidx * 3 + 3):
        acc = -tx.phase
        for s, e in segs:
            seg_len = e - s + 1
            if acc + seg_len > want:
                genomic.append(s + (want - acc) if tx.strand == "+" else e - (want - acc))
                break
            acc += seg_len
    if len(genomic) < 3:
        return "synonymous"
    ref_codon = "".join(seq[p - 1] for p in genomic).upper()
    alt_codon = "".join(alt if p == pos1 else seq[p - 1] for p in genomic).upper()
    if tx.strand == "-":  # bases already in transcript order: complement without reversing
        ref_codon, alt_codon = ref_codon.translate(_COMP), alt_codon.translate(_COMP)
    r_aa, a_aa = CODON_TABLE.get(ref_codon, "X"), CODON_TABLE.get(alt_codon, "X")
    if r_aa == a_aa:
        return "synonymous"
    if "*" in (r_aa, a_aa) or (cidx == 0 and r_aa == "M"):
        return "stop_or_start_change"
    return "missense"


def classify_snp(
    index: TranscriptIndex, seq: str, ch: str, pos1: int, alt: str
) -> tuple[str, frozenset[str]]:
    """Most severe consequence across overlapping transcripts and the set of overlapped AGIs."""
    best = len(SEVERITY) - 1
    genes: set[str] = set()
    for tx in index.overlapping(ch, pos1):
        genes.add(tx.agi)
        exons = tx.exons or tx.cds
        if any(s <= pos1 <= e for s, e in exons):
            if tx.cds and any(s <= pos1 <= e for s, e in tx.cds):
                c = _coding_consequence(tx, seq, pos1, alt)
            else:
                c = "utr" if tx.cds else "noncoding_exon"
        else:
            c = "intron"
            for (_, e1), (s2, _) in zip(exons, exons[1:], strict=False):
                if e1 < pos1 <= e1 + 2 or s2 - 2 <= pos1 < s2:
                    c = "splice_site"
        best = min(best, SEVERITY.index(c))
    return SEVERITY[best], frozenset(genes)


def cds_translation_qc(index: TranscriptIndex, seqs: dict[str, str]) -> dict[str, Any]:
    """Translate every CDS; share starting with Met, ending in stop, and free of internal stops."""
    n = met = stop = clean = 0
    for ch, txs in index.txs.items():
        for tx in txs:
            if not tx.cds or ch not in seqs:
                continue
            segs = tx.cds if tx.strand == "+" else sorted(tx.cds, key=lambda iv: -iv[1])
            nt = "".join(seqs[ch][s - 1 : e] for s, e in tx.cds).upper()
            if tx.strand == "-":
                nt = revcomp(nt)
            nt = nt[tx.phase :] if segs else nt
            prot = "".join(CODON_TABLE.get(nt[i : i + 3], "X") for i in range(0, len(nt) - 2, 3))
            if not prot:
                continue
            n += 1
            met += prot[0] == "M"
            stop += prot[-1] == "*"
            clean += "*" not in prot[:-1]
    return {
        "coding_transcripts": n,
        "start_met_share": round(met / max(n, 1), 4),
        "terminal_stop_share": round(stop / max(n, 1), 4),
        "no_internal_stop_share": round(clean / max(n, 1), 4),
    }


def run_snp_consequence_audit(repo_root: Path, sources_cfg: dict[str, Any]) -> dict[str, Any]:
    """Annotate the Arm A2 SNP sample under both annotations and quantify consequence changes."""
    src = sources_cfg["sources"]
    path = lambda k: repo_root / src[k]["local_path"]  # noqa: E731
    t10 = {
        c: s
        for k, s in load_fasta(path("ncbi_tair10_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    col = {
        c: s
        for k, s in load_fasta(path("ncbi_tair12_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    idx_a11 = TranscriptIndex(parse_transcripts(path("ncbi_araport11_tair10_gff3")))
    idx_t12 = TranscriptIndex(parse_transcripts(path("ncbi_tair12_gff3")))
    chain = ChainIndex(repo_root / "data" / "derived" / "chains" / "TAIR10_to_ColCCv2.num.chain")
    reservoirs, _ = sample_1001g_snps(path("ensembl_1001g_tair10_vcf"), t10, 20_000, 20261204)

    confusion: Counter[tuple[str, str]] = Counter()
    n = changed = pa_changed = genes_changed = genic_either = genic_changed = 0
    for ch in sorted(reservoirs):
        for pos0, ref, alt in reservoirs[ch]:
            st, tgt = chain.lift_point(ch, pos0)
            if st != "unique" or tgt is None:
                continue
            q_chr, q_pos, q_str = tgt
            q_ref, q_alt = (ref, alt) if q_str == "+" else (revcomp(ref), revcomp(alt))
            if col[q_chr][q_pos].upper() != q_ref:
                continue
            c1, g1 = classify_snp(idx_a11, t10[ch], ch, pos0 + 1, alt)
            c2, g2 = classify_snp(idx_t12, col[q_chr], q_chr, q_pos + 1, q_alt)
            n += 1
            confusion[(c1, c2)] += 1
            changed += c1 != c2
            pa_changed += (c1 in PROTEIN_ALTERING) != (c2 in PROTEIN_ALTERING)
            genes_changed += g1 != g2
            if c1 != "intergenic" or c2 != "intergenic":
                genic_either += 1
                genic_changed += c1 != c2

    pa_a11 = sum(v for (a, _), v in confusion.items() if a in PROTEIN_ALTERING)
    pa_lost = sum(
        v for (a, b), v in confusion.items() if a in PROTEIN_ALTERING and b not in PROTEIN_ALTERING
    )
    pa_gained = sum(
        v for (a, b), v in confusion.items() if a not in PROTEIN_ALTERING and b in PROTEIN_ALTERING
    )
    summary = {
        "snps_annotated": n,
        "class_changed": asdict(wilson_ci(changed, n)),
        "class_changed_among_genic": asdict(wilson_ci(genic_changed, genic_either)),
        "protein_altering_status_changed": asdict(wilson_ci(pa_changed, n)),
        "protein_altering_under_araport11": pa_a11,
        "protein_altering_lost_in_tair12": pa_lost,
        "protein_altering_gained_in_tair12": pa_gained,
        "overlapped_gene_set_changed": asdict(wilson_ci(genes_changed, n)),
        "cds_qc_araport11": cds_translation_qc(idx_a11, t10),
        "cds_qc_tair12": cds_translation_qc(idx_t12, col),
        "araport11_class_counts": dict(Counter(a for (a, _) in confusion.elements())),
        "tair12_class_counts": dict(Counter(b for (_, b) in confusion.elements())),
    }
    out = {
        "summary": summary,
        "confusion": {f"{a}|{b}": v for (a, b), v in sorted(confusion.items())},
    }
    out_path = repo_root / "data" / "derived" / "coordinates" / "snp_consequence.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    return out
