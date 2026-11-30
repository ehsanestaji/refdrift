"""Arm A2: TAIR10 -> Col-CC.v2 whole-genome alignment and UCSC .chain builder."""

from __future__ import annotations

import json
import re
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from tair12audit.liftcheck import load_fasta

CHROMOSOME_NAME_MAP: dict[str, dict[str, str]] = {
    "1": {
        "num": "1",
        "chr": "Chr1",
        "lc_chr": "chr1",
        "tair10_refseq": "NC_003070.9",
        "tair10_genbank": "CP002684.1",
        "colcc_genbank": "CP116280.1",
        "tair12_insdc": "OZ408683.1",
    },
    "2": {
        "num": "2",
        "chr": "Chr2",
        "lc_chr": "chr2",
        "tair10_refseq": "NC_003071.7",
        "tair10_genbank": "CP002685.1",
        "colcc_genbank": "CP116281.2",
        "tair12_insdc": "OZ408684.1",
    },
    "3": {
        "num": "3",
        "chr": "Chr3",
        "lc_chr": "chr3",
        "tair10_refseq": "NC_003074.8",
        "tair10_genbank": "CP002686.1",
        "colcc_genbank": "CP116282.1",
        "tair12_insdc": "OZ408685.1",
    },
    "4": {
        "num": "4",
        "chr": "Chr4",
        "lc_chr": "chr4",
        "tair10_refseq": "NC_003075.7",
        "tair10_genbank": "CP002687.1",
        "colcc_genbank": "CP116283.2",
        "tair12_insdc": "OZ408686.1",
    },
    "5": {
        "num": "5",
        "chr": "Chr5",
        "lc_chr": "chr5",
        "tair10_refseq": "NC_003076.8",
        "tair10_genbank": "CP002688.1",
        "colcc_genbank": "CP116284.1",
        "tair12_insdc": "OZ408687.1",
    },
}

_ALIAS_TO_CANON: dict[str, str] = {}
for _canon, _aliases in CHROMOSOME_NAME_MAP.items():
    for _val in _aliases.values():
        _ALIAS_TO_CANON[_val.lower()] = _canon

_CIGAR_OP_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def normalize_nuclear_chrom(raw: str) -> str | None:
    """Normalize any Arabidopsis nuclear chromosome identifier to '1'..'5', or None."""
    cleaned = raw.strip().lower()
    if cleaned in _ALIAS_TO_CANON:
        return _ALIAS_TO_CANON[cleaned]
    if cleaned.startswith("chr") and cleaned[3:] in {"1", "2", "3", "4", "5"}:
        return cleaned[3:]
    return None


@dataclass(frozen=True)
class ChainRecord:
    """One UCSC .chain alignment record (t = source TAIR10, q = target Col-CC.v2)."""

    score: int
    t_chrom: str
    t_size: int
    t_start: int
    t_end: int
    q_chrom: str
    q_size: int
    q_strand: str
    q_start: int
    q_end: int
    chain_id: int
    mapq: int
    is_primary: bool
    blocks: tuple[tuple[int, int, int], ...]  # (size, dt, dq); last has dt=0, dq=0

    def format_ucsc(self, t_alias_key: str = "num", q_alias_key: str = "num") -> str:
        """Serialize record into standard UCSC .chain text."""
        t_name = CHROMOSOME_NAME_MAP.get(self.t_chrom, {}).get(t_alias_key, self.t_chrom)
        q_name = CHROMOSOME_NAME_MAP.get(self.q_chrom, {}).get(q_alias_key, self.q_chrom)
        header = (
            f"chain {self.score} {t_name} {self.t_size} + {self.t_start} {self.t_end} "
            f"{q_name} {self.q_size} {self.q_strand} {self.q_start} {self.q_end} {self.chain_id}"
        )
        lines = [header]
        for idx, (sz, dt, dq) in enumerate(self.blocks):
            if idx + 1 < len(self.blocks):
                lines.append(f"{sz}\t{dt}\t{dq}")
            else:
                lines.append(f"{sz}")
        lines.append("")
        return "\n".join(lines)


def paf_cigar_to_chain_blocks(cigar: str) -> list[tuple[int, int, int]]:
    """Convert a minimap2 CIGAR string (t=ref, q=query) into UCSC chain (size, dt, dq) tuples."""
    blocks: list[tuple[int, int, int]] = []
    cur_match = 0
    cur_dt = 0
    cur_dq = 0

    for m in _CIGAR_OP_RE.finditer(cigar):
        length = int(m.group(1))
        op = m.group(2)
        if op in {"M", "=", "X"}:
            if cur_match > 0 and (cur_dt > 0 or cur_dq > 0):
                blocks.append((cur_match, cur_dt, cur_dq))
                cur_match = length
                cur_dt = 0
                cur_dq = 0
            else:
                cur_match += length
        elif op in {"D", "N"}:
            cur_dt += length
        elif op == "I":
            cur_dq += length

    if cur_match > 0:
        blocks.append((cur_match, 0, 0))
    return blocks


def paf_line_to_chain_record(
    line: str,
    chain_id: int,
    min_alen: int = 1000,
) -> ChainRecord | None:
    """Convert one minimap2 PAF line (TAIR10 as target, Col-CC.v2 as query) to ChainRecord."""
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 12:
        return None
    q_raw, q_size, q_s, q_e, strand = cols[0], int(cols[1]), int(cols[2]), int(cols[3]), cols[4]
    t_raw, t_size, t_s, t_e = cols[5], int(cols[6]), int(cols[7]), int(cols[8])
    nmatch, alen, mapq = int(cols[9]), int(cols[10]), int(cols[11])

    if alen < min_alen:
        return None
    t_chr = normalize_nuclear_chrom(t_raw) or t_raw
    q_chr = normalize_nuclear_chrom(q_raw) or q_raw

    cigar: str | None = None
    tp_val = "P"
    score = nmatch
    for tag in cols[12:]:
        if tag.startswith("cg:Z:"):
            cigar = tag[5:]
        elif tag.startswith("tp:A:"):
            tp_val = tag[5:]
        elif tag.startswith("AS:i:"):
            score = max(int(tag[5:]), nmatch)

    if not cigar:
        return None
    blocks = paf_cigar_to_chain_blocks(cigar)
    if not blocks:
        return None

    sum_t = sum(b[0] + b[1] for b in blocks)
    sum_q = sum(b[0] + b[2] for b in blocks)
    if sum_t != (t_e - t_s) or sum_q != (q_e - q_s):
        raise ValueError(
            f"CIGAR span mismatch on chain {chain_id}: "
            f"sum_t={sum_t} vs {t_e - t_s}, sum_q={sum_q} vs {q_e - q_s}"
        )

    if strand == "+":
        chain_q_start, chain_q_end = q_s, q_e
    elif strand == "-":
        chain_q_start, chain_q_end = q_size - q_e, q_size - q_s
    else:
        return None

    return ChainRecord(
        score=score,
        t_chrom=t_chr,
        t_size=t_size,
        t_start=t_s,
        t_end=t_e,
        q_chrom=q_chr,
        q_size=q_size,
        q_strand=strand,
        q_start=chain_q_start,
        q_end=chain_q_end,
        chain_id=chain_id,
        mapq=mapq,
        is_primary=(tp_val == "P"),
        blocks=tuple(blocks),
    )


def write_chain_variants(records: list[ChainRecord], out_dir: Path) -> dict[str, str]:
    """Write sorted UCSC .chain files across numeric, TAIR Chr, UCSC chr, and INSDC naming."""
    out_dir.mkdir(parents=True, exist_ok=True)
    sorted_recs = sorted(records, key=lambda r: r.score, reverse=True)
    reindexed = [
        ChainRecord(
            score=r.score,
            t_chrom=r.t_chrom,
            t_size=r.t_size,
            t_start=r.t_start,
            t_end=r.t_end,
            q_chrom=r.q_chrom,
            q_size=r.q_size,
            q_strand=r.q_strand,
            q_start=r.q_start,
            q_end=r.q_end,
            chain_id=idx + 1,
            mapq=r.mapq,
            is_primary=r.is_primary,
            blocks=r.blocks,
        )
        for idx, r in enumerate(sorted_recs)
    ]

    paths: dict[str, str] = {}
    variants = [
        ("num", "num", "num", "TAIR10_to_ColCCv2.num.chain"),
        ("chr", "chr", "chr", "TAIR10_to_ColCCv2.chr.chain"),
        ("lc_chr", "lc_chr", "lc_chr", "TAIR10_to_ColCCv2.ucsc_chr.chain"),
        ("insdc", "tair10_refseq", "tair12_insdc", "TAIR10_to_ColCCv2.insdc.chain"),
    ]
    for key, t_style, q_style, fname in variants:
        dest = out_dir / fname
        body = "\n".join(r.format_ucsc(t_style, q_style) for r in reindexed)
        dest.write_text(body + ("\n" if body else ""), encoding="utf-8")
        paths[key] = str(dest)

    alias_path = out_dir / "chromosome_alias_map.json"
    alias_path.write_text(json.dumps(CHROMOSOME_NAME_MAP, indent=2) + "\n", encoding="utf-8")
    return paths


def build_tair10_to_colcc_chains(
    tair10_fna: Path,
    colcc_fna: Path,
    out_dir: Path,
    min_alen: int = 1000,
    threads: int = 4,
) -> dict[str, Any]:
    """Align Col-CC.v2 nuclear chromosomes against TAIR10 and emit validated UCSC chains."""
    t10_raw = load_fasta(tair10_fna)
    col_raw = load_fasta(colcc_fna)

    t10_nuc = {
        c: seq for k, seq in t10_raw.items() if (c := normalize_nuclear_chrom(k)) is not None
    }
    col_nuc = {
        c: seq for k, seq in col_raw.items() if (c := normalize_nuclear_chrom(k)) is not None
    }

    with (
        tempfile.NamedTemporaryFile("w", suffix=".t10.fa", delete=False) as tf,
        tempfile.NamedTemporaryFile("w", suffix=".col.fa", delete=False) as qf,
    ):
        t_tmp, q_tmp = Path(tf.name), Path(qf.name)
        for ch in sorted(t10_nuc):
            tf.write(f">{ch}\n{t10_nuc[ch]}\n")
        for ch in sorted(col_nuc):
            qf.write(f">{ch}\n{col_nuc[ch]}\n")

    try:
        paf_text = subprocess.check_output(
            [
                "minimap2",
                "-cx",
                "asm5",
                "--secondary=yes",
                "-N",
                "5",
                "-p",
                "0.8",
                "-t",
                str(threads),
                str(t_tmp),
                str(q_tmp),
            ],
            stderr=subprocess.DEVNULL,
            text=True,
        )
    finally:
        t_tmp.unlink(missing_ok=True)
        q_tmp.unlink(missing_ok=True)

    paf_path = out_dir / "TAIR10_to_ColCCv2.paf"
    out_dir.mkdir(parents=True, exist_ok=True)
    paf_path.write_text(paf_text, encoding="utf-8")

    records: list[ChainRecord] = []
    for idx, line in enumerate(paf_text.splitlines(), start=1):
        rec = paf_line_to_chain_record(line, chain_id=idx, min_alen=min_alen)
        if rec is not None:
            records.append(rec)

    chain_paths = write_chain_variants(records, out_dir)

    # Compute per-chromosome TAIR10 base coverage depth (0=unaligned, 1=unique, >=2=multi-chain)
    import numpy as np

    cov_stats: dict[str, dict[str, Any]] = {}
    tot_len = 0
    tot_uniq = 0
    tot_multi = 0
    tot_unaligned = 0

    for ch in sorted(t10_nuc):
        clen = len(t10_nuc[ch])
        depth = np.zeros(clen, dtype=np.uint16)
        for r in records:
            if r.t_chrom != ch:
                continue
            cur_t = r.t_start
            for sz, dt, _ in r.blocks:
                depth[cur_t : cur_t + sz] += 1
                cur_t += sz + dt
        u0 = int(np.sum(depth == 0))
        u1 = int(np.sum(depth == 1))
        u2 = int(np.sum(depth >= 2))
        tot_len += clen
        tot_unaligned += u0
        tot_uniq += u1
        tot_multi += u2
        cov_stats[ch] = {
            "tair10_length_bp": clen,
            "colcc_v2_length_bp": len(col_nuc[ch]),
            "unique_1to1_bp": u1,
            "multi_chain_bp": u2,
            "unaligned_bp": u0,
            "unique_1to1_fraction": round(u1 / clen, 6),
        }

    summary = {
        "minimap2_preset": "asm5 (--secondary=yes -N 5 -p 0.8)",
        "min_alignment_block_bp": min_alen,
        "total_chains": len(records),
        "primary_chains": sum(1 for r in records if r.is_primary),
        "secondary_chains": sum(1 for r in records if not r.is_primary),
        "tair10_nuclear_total_bp": tot_len,
        "colcc_v2_nuclear_total_bp": sum(len(v) for v in col_nuc.values()),
        "tair10_unique_1to1_bp": tot_uniq,
        "tair10_multi_chain_bp": tot_multi,
        "tair10_unaligned_bp": tot_unaligned,
        "tair10_unique_1to1_share": round(tot_uniq / max(tot_len, 1), 6),
        "per_chromosome": cov_stats,
        "chain_files": chain_paths,
    }
    (out_dir / "chain_build_stats.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    return summary
