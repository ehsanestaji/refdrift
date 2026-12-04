"""Multi-omics transition metrics and Supplemental Data Sets S1 (42,660 loci) & S2 (850 papers)."""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any
from urllib.parse import unquote

from openpyxl import Workbook

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.consequence import parse_transcripts
from tair12audit.extract import extract_lists_from_path
from tair12audit.history import parse_gff3_loci
from tair12audit.liftcheck import ChainIndex, load_fasta
from tair12audit.proteins_splits import (
    classify_retired_fates,
    parse_tair12_te_spans,
    translate_locus_proteomes,
)
from tair12audit.stats import wilson_ci
from tair12audit.vignettes_attrition import _has_tabular_member

AGI_RE = re.compile(r"(AT[1-5]G\d{4,5})", re.IGNORECASE)
MOVED_GENE_KINDS = ("relocated_to_other_copy", "neighbour_swap")
MOVED_GENES_TSV = "config/tair12_moved_gene_agis.tsv"
TOP_FEATURES = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
TAIR12_GFF = "data/raw/ncbi/GCA_978657495.1_TAIR12_genomic.gff.gz"
# TAIR's INSDC submission (GCA_978657495.1) writes 235 gene symbols as "<name> <n>.00": a
# spreadsheet number format applied to the trailing number ("ARA 1.00" for ARA1, and "-ARA 2.00"
# for ARA-2, where the cell held -2). Real decimal names (GLR3.4, HSP22.0) have no space and
# spaced integers ("IQD 18") have no ".00", so neither matches.
INSDC_DOT00_SYMBOL_RE = re.compile(r"^(-?)(.*?\S)\s(\d+)\.00$")


@dataclass(frozen=True)
class GranularGene:
    agi: str
    symbol: str
    biotype: str
    chrom: str
    start: int
    end: int
    strand: str
    synonyms: tuple[str, ...] = ()
    insdc_symbol: str = ""  # the INSDC text when `symbol` was repaired from it, else ""

    @property
    def tss(self) -> int:
        return self.start if self.strand == "+" else self.end

    @property
    def tes(self) -> int:
        return self.end if self.strand == "+" else self.start


def _clean_symbol(raw: str, agi: str) -> str:
    """Return a real gene symbol, or "" for AGI echoes and INSDC TAIR12_<AGI> placeholders."""
    sym = unquote(raw).strip()
    up = sym.upper()
    if not sym or up == agi or up.startswith("TAIR12_") or sym.startswith("gene-"):
        return ""
    return sym


def repair_insdc_symbol(sym: str) -> str:
    """Undo the spreadsheet ".00" format: "ARA 1.00" -> "ARA1", "-ARA 2.00" -> "ARA-2".

    Any other symbol is returned unchanged.
    """
    m = INSDC_DOT00_SYMBOL_RE.match(sym)
    if not m:
        return sym
    minus, name, number = m.groups()
    return f"{name}-{number}" if minus else f"{name}{number}"


def _parse_synonyms(raw: str, agi: str) -> tuple[str, ...]:
    """Split a GFF3 gene_synonym list (comma-separated, values percent-encoded)."""
    out: list[str] = []
    for part in raw.split(","):
        syn = unquote(part).strip()
        if syn and syn.upper() != agi and syn not in out:
            out.append(syn)
    return tuple(out)


@dataclass(frozen=True)
class MovedGene:
    """A retained AGI that TAIR documents as now naming a different gene."""

    kind: str
    adopted_model_of: str = ""
    gene_at_original_copy: str = ""
    sequence_vs_araport11: str = ""


def load_moved_gene_agis(path: Path) -> dict[str, MovedGene]:
    """Read TAIR's documented AGIs that now name a different gene.

    ``relocated_to_other_copy``: TAIR12 kept the AGI but put it on another copy of the gene
    (TAIR12_name_moved_loci.tsv, with TAIR's sequence verdict and the TAIR12 gene now at the
    original copy). ``neighbour_swap``: TAIR12 kept the AGI but adopted the neighbouring gene's
    model, whose AGI was retired (TAIR12 FAQ). Column ``source`` names the TAIR document.
    """
    moved: dict[str, MovedGene] = {}
    with path.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            agi, kind = r["agi"].strip().upper(), r["kind"].strip()
            if kind not in MOVED_GENE_KINDS:
                raise ValueError(f"{path}: unknown kind {kind!r} for {agi}")
            if agi in moved:
                raise ValueError(f"{path}: duplicate AGI {agi}")
            moved[agi] = MovedGene(
                kind=kind,
                adopted_model_of=(r.get("adopted_model_of") or "").strip().upper(),
                gene_at_original_copy=(r.get("tair12_gene_at_original_copy") or "").strip().upper(),
                sequence_vs_araport11=(r.get("sequence_vs_araport11") or "").strip(),
            )
    return moved


def parse_granular_nuclear_genes(gff_path: Path) -> dict[str, GranularGene]:
    """Parse nuclear AT[1-5]G genes with granular gene_biotype, symbol, and coordinates."""
    genes: dict[str, GranularGene] = {}
    opener = gzip.open if gff_path.name.endswith(".gz") else open
    with opener(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] not in TOP_FEATURES:
                continue
            ch = normalize_nuclear_chrom(ps[0])
            if not ch:
                continue
            attrs = dict(kv.split("=", 1) for kv in ps[8].split(";") if "=" in kv)
            agi = next(
                (
                    m.group(1).upper()
                    for k in ("locus_tag", "ID", "Name", "gene_id")
                    if (m := AGI_RE.search(attrs.get(k, "")))
                ),
                None,
            )
            if not agi:
                continue
            raw = _clean_symbol(attrs.get("gene") or attrs.get("Name") or "", agi)
            sym = repair_insdc_symbol(raw)
            syns = _parse_synonyms(attrs.get("gene_synonym", ""), agi)
            gb = attrs.get("gene_biotype") or attrs.get("biotype") or ps[2]
            genes[agi] = GranularGene(
                agi, sym, gb, ch, int(ps[3]), int(ps[4]), ps[6], syns, raw if raw != sym else ""
            )
    return genes


def insdc_symbol_repairs(genes: dict[str, GranularGene]) -> dict[str, str]:
    """Return {AGI: original INSDC text} for every symbol that repair_insdc_symbol changed."""
    return {agi: g.insdc_symbol for agi, g in sorted(genes.items()) if g.insdc_symbol}


def tair12_insdc_symbol_repairs(repo_root: Path) -> dict[str, str]:
    """Return {AGI: original INSDC text} for the repaired TAIR12 symbols (read from the GFF3)."""
    return insdc_symbol_repairs(parse_granular_nuclear_genes(repo_root / TAIR12_GFF))


def opposite_strand_partners(genes: dict[str, GranularGene]) -> dict[str, tuple[str, ...]]:
    """Return, per gene, the AGIs of genes whose body overlaps it on the opposite strand."""
    by_chr_strand: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
    for g in genes.values():
        by_chr_strand[(g.chrom, g.strand)].append((g.start, g.end, g.agi))
    for k in by_chr_strand:
        by_chr_strand[k].sort()
    partners: dict[str, tuple[str, ...]] = {}
    for g in genes.values():
        opp = "-" if g.strand == "+" else "+"
        hits: list[str] = []
        for s, e, other in by_chr_strand.get((g.chrom, opp), []):
            if s > g.end:
                break
            if e >= g.start:
                hits.append(other)
        partners[g.agi] = tuple(hits)
    return partners


def count_antisense_overlaps(genes: dict[str, GranularGene]) -> dict[str, Any]:
    """Count coding genes overlapped on the opposite strand by any nuclear gene."""
    partners = opposite_strand_partners(genes)
    coding = [g for g in genes.values() if g.biotype == "protein_coding"]
    any_opp = sum(1 for g in coding if partners[g.agi])
    nc_opp = sum(
        1 for g in coding if any(genes[o].biotype != "protein_coding" for o in partners[g.agi])
    )
    tot = len(coding)
    return {
        "protein_coding_total": tot,
        "overlapped_by_opposite_strand_gene": asdict(wilson_ci(any_opp, tot)),
        "overlapped_by_opposite_strand_noncoding": asdict(wilson_ci(nc_opp, tot)),
    }


def compute_boundary_shifts(
    g11: dict[str, GranularGene],
    g12: dict[str, GranularGene],
    chain_idx: ChainIndex,
) -> tuple[dict[str, Any], dict[str, tuple[int | None, int | None]]]:
    """Compute lifted 5'-TSS and 3'-TES shifts (bp) for every retained gene.

    Per-locus shifts are signed in the direction of transcription: TAIR12 end minus the
    chain-lifted Araport11 end, negated on the minus strand. A positive TSS shift means the
    TAIR12 5' end lies downstream (shorter 5' end); a positive TES shift means the TAIR12
    3' end lies downstream (longer 3' end). The summary statistics use absolute shifts of
    genes that are protein-coding in both releases.
    """
    per_locus: dict[str, tuple[int | None, int | None]] = {}
    tss_shifts: list[int] = []
    tes_shifts: list[int] = []
    for agi, a in g11.items():
        b = g12.get(agi)
        if not b:
            continue
        sign = 1 if b.strand == "+" else -1
        st1, p1 = chain_idx.lift_point(a.chrom, a.tss - 1)
        st2, p2 = chain_idx.lift_point(a.chrom, a.tes - 1)
        dtss = (
            (b.tss - (p1[1] + 1)) * sign
            if st1 == "unique" and p1 and p1[0] == b.chrom and a.strand == b.strand
            else None
        )
        dtes = (
            (b.tes - (p2[1] + 1)) * sign
            if st2 == "unique" and p2 and p2[0] == b.chrom and a.strand == b.strand
            else None
        )
        per_locus[agi] = (dtss, dtes)
        coding = a.biotype == "protein_coding" and b.biotype == "protein_coding"
        if coding and dtss is not None and dtes is not None:
            tss_shifts.append(abs(dtss))
            tes_shifts.append(abs(dtes))

    n = len(tss_shifts)
    summary = {
        "lifted_retained_coding_genes": n,
        "tss_shifted_gt_0bp": asdict(wilson_ci(sum(x > 0 for x in tss_shifts), n)),
        "tss_shifted_ge_50bp": asdict(wilson_ci(sum(x >= 50 for x in tss_shifts), n)),
        "tss_shifted_ge_200bp": asdict(wilson_ci(sum(x >= 200 for x in tss_shifts), n)),
        "tss_shifted_ge_500bp": asdict(wilson_ci(sum(x >= 500 for x in tss_shifts), n)),
        "tes_shifted_gt_0bp": asdict(wilson_ci(sum(x > 0 for x in tes_shifts), n)),
        "tes_shifted_ge_50bp": asdict(wilson_ci(sum(x >= 50 for x in tes_shifts), n)),
        "tes_shifted_ge_200bp": asdict(wilson_ci(sum(x >= 200 for x in tes_shifts), n)),
        "tes_shifted_ge_500bp": asdict(wilson_ci(sum(x >= 500 for x in tes_shifts), n)),
    }
    return summary, per_locus


def summarize_granular_biotypes(
    g11: dict[str, GranularGene],
    g12: dict[str, GranularGene],
) -> dict[str, Any]:
    """Return Araport11 survival/removal and TAIR12 addition counts by granular gene_biotype."""
    araport_by_bt = {
        bt: {
            "araport11_total": (tot := sum(1 for g in g11.values() if g.biotype == bt)),
            "retained_in_tair12": (
                kept := sum(1 for a, g in g11.items() if g.biotype == bt and a in g12)
            ),
            "removed_in_tair12": tot - kept,
            "removed_share": round((tot - kept) / max(tot, 1), 4),
        }
        for bt in sorted({g.biotype for g in g11.values()})
    }
    tair_by_bt = {
        bt: {
            "tair12_total": sum(1 for g in g12.values() if g.biotype == bt),
            "new_in_tair12": sum(1 for a, g in g12.items() if g.biotype == bt and a not in g11),
        }
        for bt in sorted({g.biotype for g in g12.values()})
    }
    return {"araport11_by_biotype": araport_by_bt, "tair12_by_biotype": tair_by_bt}


def _recommended_action(
    status: str,
    prot_state: str,
    targets: str,
    fate: str = "",
    moved: MovedGene | None = None,
) -> str:
    if moved and status in {"unchanged", "model_changed"}:
        if moved.kind == "neighbour_swap":
            return (
                f"AGI now names a different gene: TAIR12 gave it the model of neighbouring "
                f"{moved.adopted_model_of} (AGI retired); check which gene your data refers to"
            )
        seq = moved.sequence_vs_araport11
        seq = f" (TAIR: sequence {seq})" if seq else ""
        old = (
            f"the copy at the Araport11 position is now {moved.gene_at_original_copy}"
            if moved.gene_at_original_copy
            else "TAIR12 has no gene at the Araport11 position"
        )
        return (
            f"AGI now names a different gene copy{seq}; {old}; check which copy your data "
            "(mutation, primer, TAIR10 coordinates) refers to"
        )
    if status == "unchanged":
        return "Keep AGI; update genomic coordinates to Col-CC.v2"
    if status == "model_changed":
        if prot_state in {
            "identical_isoform_proteome",
            "longest_orf_identical",
            "shared_isoform_preserved",
        }:
            return "Keep AGI; re-quantify UTR/isoform-sensitive assays on native TAIR12"
        return "Keep AGI; inspect updated coding sequence or biotype in TAIR12"
    if status == "reassigned":
        return f"Drop from active gene lists; reassigned to repeat/rRNA ({targets or 'repeat'})"
    if status == "merged":
        return f"Map to merged TAIR12 target AGI ({targets})"
    if status == "retired":
        if fate == "split_candidate":
            return f"Candidate split; check the overlapping TAIR12 loci {targets}"
        if fate == "overlaps_new_tair12_locus":
            return f"Verify obsolete locus; overlaps TAIR12 loci {targets} on Col-CC.v2"
        if fate == "overlaps_preexisting_loci_only":
            return f"Drop obsolete AGI; overlaps only loci already present in Araport11 ({targets})"
        if fate == "retyped_to_at_te_locus":
            return f"Drop from active gene lists; region now a transposable element ({targets})"
        if fate == "unlifted_or_ambiguous":
            return "Drop obsolete AGI; position does not lift uniquely to Col-CC.v2"
        if targets:
            return f"Verify obsolete locus; overlaps {targets} on Col-CC.v2"
        return "Drop obsolete AGI; unannotated on Col-CC.v2"
    if status == "new_in_tair12":
        return "Newly annotated in TAIR12; include in native TAIR12 analyses"
    return "Inspect locus in TAIR12 JBrowse2"


def _write_xlsx(sheets: list[tuple[str, list[str], list[list[Any]]]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    wb = Workbook(write_only=True)
    for title, header, rows in sheets:
        ws = wb.create_sheet(title=title[:31])
        ws.append(header)
        for r in rows:
            ws.append(r)
    wb.save(out_path)


def _norm_fna(path: Path) -> dict[str, str]:
    return {c: s for k, s in load_fasta(path).items() if (c := normalize_nuclear_chrom(k))}


def run_multiomics_and_datasets(repo_root: Path) -> dict[str, Any]:
    """Compute multi-omics boundary/biotype metrics and write Supplemental Data Sets S1 & S2."""
    g11_gff = repo_root / "data/raw/ncbi/GCF_000001735.4_TAIR10.1_genomic.gff.gz"
    g11_fna = repo_root / "data/raw/ncbi/GCF_000001735.4_TAIR10.1_genomic.fna.gz"
    g12_gff = repo_root / TAIR12_GFF
    g12_fna = repo_root / "data/raw/ncbi/GCA_978657495.1_TAIR12_genomic.fna.gz"

    map_rows = {
        r["agi"]: r
        for r in csv.DictReader(
            (repo_root / "data/derived/tair12_locus_transition_map.tsv").open(encoding="utf-8"),
            delimiter="\t",
        )
    }
    g11 = parse_granular_nuclear_genes(g11_gff)
    g12 = parse_granular_nuclear_genes(g12_gff)
    chain_idx = ChainIndex(repo_root / "data/derived/chains/TAIR10_to_ColCCv2.num.chain")

    biotypes = summarize_granular_biotypes(g11, g12)
    boundaries, per_locus_shifts = compute_boundary_shifts(g11, g12, chain_idx)
    ov_a11 = count_antisense_overlaps(g11)
    ov_t12 = count_antisense_overlaps(g12)
    opp11 = opposite_strand_partners(g11)
    opp12 = opposite_strand_partners(g12)

    prot_a11 = translate_locus_proteomes(parse_transcripts(g11_gff), _norm_fna(g11_fna))
    prot_t12 = translate_locus_proteomes(parse_transcripts(g12_gff), _norm_fna(g12_fna))

    a11_loci, _, _ = parse_gff3_loci(g11_gff)
    t12_loci, _, _ = parse_gff3_loci(g12_gff)
    retired_fates = classify_retired_fates(
        [agi for agi, r in map_rows.items() if r["status"] == "retired"],
        a11_loci,
        t12_loci,
        chain_idx,
        parse_tair12_te_spans(g12_gff),
    )
    moved_genes = load_moved_gene_agis(repo_root / MOVED_GENES_TSV)
    not_retained = sorted(
        a
        for a in moved_genes
        if map_rows.get(a, {}).get("status") not in {"unchanged", "model_changed"}
    )
    if not_retained:
        raise ValueError(f"{MOVED_GENES_TSV}: not retained Araport11 loci: {not_retained}")

    s1_hdr = (
        "agi_id gene_symbol transition_class model_change_subtype araport11_biotype "
        "tair12_biotype araport11_chr araport11_start araport11_end araport11_strand "
        "tair12_colcc_chr tair12_colcc_start tair12_colcc_end tair12_strand "
        "lifted_tss_shift_bp lifted_tes_shift_bp protein_conservation "
        "replacement_or_colcc_overlap recommended_action retired_fate colcc_overlap_targets "
        "lifted_tss_shift_signed_bp lifted_tes_shift_signed_bp "
        "tair12_opposite_strand_overlap_agis araport11_opposite_strand_overlap_agis "
        "araport11_gene_symbol araport11_gene_synonyms tair12_moved_gene_kind"
    ).split()
    s1_rows: list[list[Any]] = []
    for agi in sorted(map_rows):
        mr = map_rows[agi]
        status = mr["status"]
        a, b = g11.get(agi), g12.get(agi)
        sym = (b.symbol if b and b.symbol else (a.symbol if a else "")) or ""
        dtss, dtes = per_locus_shifts.get(agi, (None, None))
        p_state = "not_protein_coding"
        if a and a.biotype == "protein_coding" and status in {"unchanged", "model_changed"}:
            sa, sb = prot_a11.get(agi, set()), prot_t12.get(agi, set())
            la = max(sa, key=lambda x: (len(x), x)) if sa else ""
            lb = max(sb, key=lambda x: (len(x), x)) if sb else ""
            if not sb:
                p_state = "demoted_noncoding_or_pseudogene"
            elif sa == sb:
                p_state = "identical_isoform_proteome"
            elif la == lb:
                p_state = "longest_orf_identical"
            elif sa & sb:
                p_state = "shared_isoform_preserved"
            else:
                p_state = "all_proteins_altered"
        elif status == "new_in_tair12" and b and b.biotype == "protein_coding":
            p_state = "new_protein_coding_in_tair12"

        targets = mr.get("targets", "") or ""
        fate, fate_targets = "", ()
        if status == "retired" and agi in retired_fates:
            fate, fate_targets = retired_fates[agi]
            targets = targets or ",".join(fate_targets)

        a_coords = [f"Chr{a.chrom}", a.start, a.end, a.strand] if a else ["", "", "", ""]
        b_coords = [f"Chr{b.chrom}", b.start, b.end, b.strand] if b else ["", "", "", ""]
        s1_rows.append(
            [
                agi,
                sym,
                status,
                mr.get("model_change_subtype", ""),
                a.biotype if a else "",
                b.biotype if b else "",
                *a_coords,
                *b_coords,
                abs(dtss) if dtss is not None else "",
                abs(dtes) if dtes is not None else "",
                p_state,
                targets,
                _recommended_action(status, p_state, targets, fate, moved_genes.get(agi)),
                fate,
                ",".join(fate_targets),
                dtss if dtss is not None else "",
                dtes if dtes is not None else "",
                ",".join(opp12.get(agi, ())),
                ",".join(opp11.get(agi, ())),
                a.symbol if a else "",
                "|".join(a.synonyms) if a else "",
                moved_genes[agi].kind if agi in moved_genes else "",
            ]
        )

    s1_tsv = repo_root / "data/derived/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv"
    with s1_tsv.open("w", encoding="utf-8", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows([s1_hdr, *s1_rows])

    n_symbol_repairs = len(insdc_symbol_repairs(g12))
    s1_readme = [
        ["agi_id", "Nuclear Arabidopsis Genome Initiative (AGI) locus identifier"],
        [
            "gene_symbol",
            "Gene symbol: TAIR12 INSDC symbol when present, else the Araport11 RefSeq symbol. "
            f"The {n_symbol_repairs} INSDC symbols written as '<name> <n>.00' by spreadsheet "
            "number formatting are repaired to '<name><n>' ('<name>-<n>' when written with a "
            "leading minus, e.g. '-ARA 2.00' -> ARA-2); the original text stays "
            "searchable in the lookup index",
        ],
        [
            "transition_class",
            "unchanged, model_changed, retired, reassigned, merged, or new_in_tair12",
        ],
        ["model_change_subtype", "utr_or_isoform_only vs cds_or_biotype for model_changed loci"],
        ["araport11_biotype", "Granular gene_biotype in NCBI RefSeq Araport11 (GCF_000001735.4)"],
        ["tair12_biotype", "Granular biotype in INSDC TAIR12 on Col-CC.v2 (GCA_978657495.1)"],
        ["araport11_chr..strand", "1-based closed coordinates on TAIR10 nuclear chromosomes"],
        ["tair12_colcc_chr..strand", "1-based closed coordinates on Col-CC.v2 nuclear chromosomes"],
        [
            "lifted_tss_shift_bp",
            "Absolute 5'-TSS shift (bp) between chain-lifted Araport11 and TAIR12 (retained "
            "loci with a unique same-strand lift; manuscript statistics use coding loci only)",
        ],
        [
            "lifted_tes_shift_bp",
            "Absolute 3'-TES shift (bp) between chain-lifted Araport11 and TAIR12",
        ],
        ["protein_conservation", "Amino-acid sequence comparison across translated CDS isoforms"],
        [
            "replacement_or_colcc_overlap",
            "Merge/repeat target; for retired loci the TAIR12 genes (or AT[1-5]TE loci) that "
            "share >=50% of either interval on the same Col-CC.v2 strand",
        ],
        ["recommended_action", "Practical guidance for reconciling legacy Araport11 datasets"],
        [
            "retired_fate",
            "Retired loci only: split_candidate (>=2 overlapping genes new in TAIR12), "
            "overlaps_new_tair12_locus, overlaps_preexisting_loci_only (overlaps only loci "
            "already in Araport11), retyped_to_at_te_locus, unannotated_on_colcc, or "
            "unlifted_or_ambiguous",
        ],
        [
            "colcc_overlap_targets",
            "Retired loci only: the loci behind retired_fate, comma-separated: same-strand "
            "TAIR12 AT[1-5]G genes for the three overlap fates, AT[1-5]TE loci for "
            "retyped_to_at_te_locus, empty otherwise",
        ],
        [
            "lifted_tss_shift_signed_bp",
            "Signed 5'-TSS shift in transcript direction: positive = TAIR12 TSS downstream "
            "(5' end shortened), negative = upstream (5' end extended)",
        ],
        [
            "lifted_tes_shift_signed_bp",
            "Signed 3'-TES shift in transcript direction: positive = TAIR12 TES downstream "
            "(3' end extended), negative = upstream (3' end shortened)",
        ],
        [
            "tair12_opposite_strand_overlap_agis",
            "TAIR12 AT[1-5]G genes whose gene body overlaps this gene on the opposite strand",
        ],
        [
            "araport11_opposite_strand_overlap_agis",
            "Araport11 AT[1-5]G genes whose gene body overlaps this gene on the opposite strand",
        ],
        ["araport11_gene_symbol", "Gene symbol in NCBI RefSeq Araport11, when present"],
        [
            "araport11_gene_synonyms",
            "Gene synonyms in NCBI RefSeq Araport11, separated by |",
        ],
        [
            "tair12_moved_gene_kind",
            "Retained AGIs that TAIR documents as now naming a different gene: "
            "relocated_to_other_copy (TAIR12 put the AGI on another copy of the gene; "
            "TAIR12_name_moved_loci.tsv) or neighbour_swap (TAIR12 adopted the neighbouring "
            "gene's model, whose AGI was retired; TAIR12 FAQ); empty otherwise",
        ],
    ]
    _write_xlsx(
        [
            ("S1_Locus_Transition_Map", s1_hdr, s1_rows),
            ("README_Columns", ["Column", "Description"], s1_readme),
        ],
        repo_root
        / "dist/supplementary_datasets/Supplementary_Data_Set_S1_Locus_Transition_Map.xlsx",
    )

    a1 = json.loads(
        (repo_root / "data/derived/a1/arm_a1_confirmatory_summary.json").read_text(encoding="utf-8")
    )
    supp_dir = repo_root / "data/raw/epmc/supplements"
    lists_tsv = list(
        csv.DictReader(
            (repo_root / "data/derived/a1/confirmatory_lists.tsv").open(encoding="utf-8"),
            delimiter="\t",
        )
    )
    by_pmcid: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in lists_tsv:
        if row.get("h4_supplement") != "True":
            by_pmcid[row["pmcid"]].append(row)

    s2_hdr = [
        "pmcid",
        "pmid",
        "doi",
        "pub_year",
        "journal",
        "title",
        "supplement_status",
        "qualifying_gene_list_columns",
        "primary_id_columns",
        "nuclear_agi_mentions",
        "stale_tair12_agi_mentions",
        "has_stale_tair12_agi",
    ]
    s2_tsv = repo_root / "data/derived/Supplementary_Data_Set_S2_Sampled_850_Articles.tsv"
    cached_status: dict[str, str] = {}
    if s2_tsv.exists():
        for r in csv.DictReader(s2_tsv.open(encoding="utf-8"), delimiter="\t"):
            cached_status[r["pmcid"]] = r["supplement_status"]

    s2_rows: list[list[Any]] = []
    for p in a1["attempted_papers"]:
        pmcid = p["pmcid"]
        prows = by_pmcid.get(pmcid, [])
        outcome = p.get("outcome", "")
        if prows:
            detail = "downloaded_with_qualifying_gene_lists"
        elif pmcid in cached_status:
            detail = cached_status[pmcid]
        elif outcome == "no_gene_list":
            pkg = [f for f in supp_dir.glob(f"{pmcid}*") if not f.name.endswith(".json")]
            if not pkg or not _has_tabular_member(pkg):
                detail = "downloaded_pdf_or_media_only"
            else:
                has_any = False
                for f in pkg:
                    try:
                        if extract_lists_from_path(f, min_nuclear_agis=1):
                            has_any = True
                            break
                    except Exception:
                        continue
                detail = (
                    "downloaded_tabular_1_to_9_nuclear_agis"
                    if has_any
                    else "downloaded_tabular_zero_nuclear_agis"
                )
        else:
            detail = outcome or "skipped_oversized_gt_40mb"

        n_cols = len(prows)
        n_prim = sum(1 for r in prows if r.get("is_primary_id_column") == "True")
        n_mentions = sum(int(r.get("n_distinct_nuclear", 0)) for r in prows)
        n_stale = sum(int(r.get("n_affected_nuclear", 0)) for r in prows)
        has_stale = any(int(r.get("n_affected_nuclear", 0)) > 0 for r in prows)
        s2_rows.append(
            [
                pmcid,
                p.get("pmid", ""),
                p.get("doi", ""),
                p.get("pub_year", ""),
                p.get("journal", ""),
                p.get("title", ""),
                detail,
                n_cols,
                n_prim,
                n_mentions,
                n_stale,
                "yes" if has_stale else ("no" if n_cols > 0 else "na"),
            ]
        )

    with s2_tsv.open("w", encoding="utf-8", newline="") as fh:
        csv.writer(fh, delimiter="\t").writerows([s2_hdr, *s2_rows])

    list_hdr = [k for k in (lists_tsv[0].keys() if lists_tsv else ()) if k != "h4_supplement"]
    list_rows = [[r[k] for k in list_hdr] for r in lists_tsv if r.get("h4_supplement") != "True"]
    a2 = json.loads(
        (repo_root / "data/derived/coordinates/arm_a2_summary.json").read_text(encoding="utf-8")
    )
    geo_hdr = ["series_accession", "intervals_evaluated", "failed_or_ambiguous", "failure_rate"]
    geo_rows = [
        [
            g["accession"],
            g["total"],
            g["non_unambiguous_or_failed"],
            round(g["non_unambiguous_or_failed"] / max(g["total"], 1), 6),
        ]
        for g in a2.get("geo_beds", {}).get("per_series", [])
    ]
    s2_readme = [
        [
            "Sampled_850_Articles",
            "All 850 stratified open-access Arabidopsis articles (50/year, 2010-2026)",
        ],
        [
            "Qualifying_1014_Gene_Lists",
            "All 1,014 extracted supplementary gene-list columns (>=10 nuclear AGIs)",
        ],
        ["Evaluated_GEO_BED_Series", "All 24 evaluated Arabidopsis GEO BED interval series"],
    ]
    _write_xlsx(
        [
            ("Sampled_850_Articles", s2_hdr, s2_rows),
            ("Qualifying_1014_Gene_Lists", list_hdr, list_rows),
            ("Evaluated_GEO_BED_Series", geo_hdr, geo_rows),
            ("README_Sheets", ["Sheet", "Description"], s2_readme),
        ],
        repo_root
        / "dist/supplementary_datasets/Supplementary_Data_Set_S2_Sampled_850_Articles_and_GEO.xlsx",
    )

    out = {
        "granular_biotypes": biotypes,
        "coding_boundary_shifts": boundaries,
        "antisense_overlaps": {"araport11": ov_a11, "tair12": ov_t12},
        "supplemental_datasets": {
            "s1_total_loci": len(s1_rows),
            "s2_total_articles": len(s2_rows),
            "s2_total_qualifying_lists": len(list_rows),
        },
    }
    out_p = repo_root / "data/derived/day1/multiomics_impacts.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return out
