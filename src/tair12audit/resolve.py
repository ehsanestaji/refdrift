"""Arm A1 resolution: classify extracted supplementary gene lists and aggregate statistics."""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

from tair12audit.extract import ExtractedGeneList
from tair12audit.history import AFFECTED_CLASSES, A0Map
from tair12audit.stats import cluster_bootstrap_ci, logistic_year_trend, wilson_ci


def export_locus_transition_map_tsv(a0_map: A0Map, out_tsv: Path) -> int:
    """Export all Araport11 and newly added TAIR12 nuclear AGIs to a per-locus TSV map."""
    import csv

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    rows: list[list[str]] = []
    for agi in sorted(a0_map.araport11_statuses):
        st = a0_map.araport11_statuses[agi]
        rows.append(
            [
                st.agi,
                st.status,
                st.araport11_biotype or "",
                st.tair12_biotype or "",
                st.model_change_subtype or "",
                ",".join(st.targets),
                "GCF_000001735.4_to_GCA_978657495.1",
            ]
        )
    for agi in sorted(a0_map.new_in_tair12):
        rows.append(
            [
                agi,
                "new_in_tair12",
                "",
                a0_map.new_in_tair12[agi],
                "",
                "",
                "GCA_978657495.1",
            ]
        )
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            [
                "agi",
                "status",
                "araport11_biotype",
                "tair12_biotype",
                "model_change_subtype",
                "targets",
                "source_release",
            ]
        )
        writer.writerows(rows)
    return len(rows)


@dataclass(frozen=True)
class PaperGeneList:
    """Extracted gene list paired with paper metadata."""

    paper_id: str
    pmcid: str | None
    doi: str | None
    pub_year: int
    journal: str
    extracted: ExtractedGeneList


@dataclass(frozen=True)
class ResolvedGeneList:
    """Per-list TAIR12 classification counts and exposure flags."""

    paper_id: str
    pmcid: str | None
    doi: str | None
    pub_year: int
    journal: str
    source_file: str
    sheet_or_table: str
    column_index: int
    column_header: str
    list_type: str
    is_primary_id_column: bool
    agi_row_fraction: float
    n_nuclear: int
    n_organellar: int
    n_unchanged: int
    n_model_changed: int
    n_retired: int
    n_split: int
    n_merged: int
    n_reassigned: int
    n_new_in_tair12: int
    n_not_found: int
    n_affected: int
    is_affected: bool
    has_model_change: bool
    affected_loci: tuple[str, ...]


def resolve_gene_list(item: PaperGeneList, a0_map: A0Map) -> ResolvedGeneList:
    """Classify every nuclear AGI in a list against the A0 transition map."""
    counts: Counter[str] = Counter()
    affected_loci: list[str] = []

    for locus in item.extracted.nuclear_loci:
        st = a0_map.classify(locus)
        counts[st.status] += 1
        if st.status in AFFECTED_CLASSES:
            affected_loci.append(locus)

    n_affected = sum(counts[c] for c in AFFECTED_CLASSES)
    n_model_changed = counts["model_changed"]

    return ResolvedGeneList(
        paper_id=item.paper_id,
        pmcid=item.pmcid,
        doi=item.doi,
        pub_year=item.pub_year,
        journal=item.journal,
        source_file=item.extracted.source_file,
        sheet_or_table=item.extracted.sheet_or_table,
        column_index=item.extracted.column_index,
        column_header=item.extracted.column_header,
        list_type=item.extracted.list_type,
        is_primary_id_column=item.extracted.is_primary_id_column,
        agi_row_fraction=item.extracted.agi_row_fraction,
        n_nuclear=len(item.extracted.nuclear_loci),
        n_organellar=len(item.extracted.organellar_loci),
        n_unchanged=counts["unchanged"],
        n_model_changed=n_model_changed,
        n_retired=counts["retired"],
        n_split=counts["split"],
        n_merged=counts["merged"],
        n_reassigned=counts["reassigned"],
        n_new_in_tair12=counts["new_in_tair12"],
        n_not_found=counts["not_found"],
        n_affected=n_affected,
        is_affected=n_affected > 0,
        has_model_change=n_model_changed > 0,
        affected_loci=tuple(affected_loci),
    )


def summarize_resolved_lists(
    resolved: Sequence[ResolvedGeneList],
    seed: int = 20261130,
    n_boot: int = 10000,
) -> dict[str, Any]:
    """Compute headline per-list, per-paper, per-gene, by-year, and by-type summaries."""
    n_lists = len(resolved)
    n_affected_lists = sum(1 for r in resolved if r.is_affected)
    n_model_changed_lists = sum(1 for r in resolved if r.has_model_change)

    list_wilson = wilson_ci(n_affected_lists, n_lists)
    model_wilson = wilson_ci(n_model_changed_lists, n_lists)

    by_paper: dict[str, list[int]] = {}
    for r in resolved:
        by_paper.setdefault(r.paper_id, []).append(1 if r.is_affected else 0)

    list_cluster_boot = cluster_bootstrap_ci(by_paper, n_boot=n_boot, seed=seed)
    n_papers = len(by_paper)
    n_affected_papers = sum(1 for flags in by_paper.values() if any(flags))
    paper_wilson = wilson_ci(n_affected_papers, n_papers)

    total_gene_mentions = sum(r.n_nuclear for r in resolved)
    total_affected_mentions = sum(r.n_affected for r in resolved)
    gene_mention_wilson = wilson_ci(total_affected_mentions, total_gene_mentions)

    by_year_lists: dict[int, list[ResolvedGeneList]] = {}
    by_type_lists: dict[str, list[ResolvedGeneList]] = {}
    for r in resolved:
        by_year_lists.setdefault(r.pub_year, []).append(r)
        by_type_lists.setdefault(r.list_type, []).append(r)

    year_breakdown = {}
    for yr in sorted(by_year_lists):
        items = by_year_lists[yr]
        w = wilson_ci(sum(1 for x in items if x.is_affected), len(items))
        year_breakdown[str(yr)] = asdict(w)

    type_breakdown = {}
    for ltype in sorted(by_type_lists):
        items = by_type_lists[ltype]
        w = wilson_ci(sum(1 for x in items if x.is_affected), len(items))
        type_breakdown[ltype] = asdict(w)

    trend = logistic_year_trend(
        [r.pub_year for r in resolved],
        [1 if r.is_affected else 0 for r in resolved],
    )
    # Paper-clustered bootstrap 95% CI for annual logistic odds ratio
    paper_ids = sorted({r.paper_id for r in resolved})
    by_p_rows: dict[str, list[tuple[int, int]]] = {}
    for r in resolved:
        by_p_rows.setdefault(r.paper_id, []).append((r.pub_year, 1 if r.is_affected else 0))
    if len(paper_ids) >= 2 and len({r.pub_year for r in resolved}) >= 2:
        rng_tr = np.random.default_rng(seed)
        boot_ors: list[float] = []
        n_boot_tr = min(n_boot, 2000)
        for _ in range(n_boot_tr):
            sampled_p = rng_tr.choice(paper_ids, size=len(paper_ids), replace=True)
            ys_b: list[int] = []
            fl_b: list[int] = []
            for pid in sampled_p:
                for y_v, f_v in by_p_rows[str(pid)]:
                    ys_b.append(y_v)
                    fl_b.append(f_v)
            if len(set(ys_b)) >= 2 and 0 < sum(fl_b) < len(fl_b):
                b_tr = logistic_year_trend(ys_b, fl_b)
                if b_tr.get("odds_ratio_per_year") is not None:
                    boot_ors.append(float(b_tr["odds_ratio_per_year"]))
        if boot_ors:
            trend["or_cluster_bootstrap_95ci"] = [
                round(float(np.percentile(boot_ors, 2.5)), 4),
                round(float(np.percentile(boot_ors, 97.5)), 4),
            ]
        else:
            trend["or_cluster_bootstrap_95ci"] = [1.0, 1.0]
    else:
        trend["or_cluster_bootstrap_95ci"] = [1.0, 1.0]

    primary_only = [r for r in resolved if r.is_primary_id_column]
    prim_wilson = wilson_ci(sum(1 for r in primary_only if r.is_affected), len(primary_only))
    prim_by_paper: dict[str, list[int]] = {}
    for r in primary_only:
        prim_by_paper.setdefault(r.paper_id, []).append(1 if r.is_affected else 0)
    prim_cluster_boot = cluster_bootstrap_ci(prim_by_paper, n_boot=n_boot, seed=seed)

    return {
        "denominators": {
            "papers_with_lists": n_papers,
            "lists": n_lists,
            "primary_id_lists": len(primary_only),
            "nuclear_agi_entries_in_lists": total_gene_mentions,
            "organellar_agi_entries_excluded": sum(r.n_organellar for r in resolved),
        },
        "per_list_affected_wilson": asdict(list_wilson),
        "per_list_affected_cluster_bootstrap": asdict(list_cluster_boot),
        "per_primary_id_list_affected_wilson": asdict(prim_wilson),
        "per_primary_id_list_cluster_bootstrap": asdict(prim_cluster_boot),
        "per_list_model_changed_wilson": asdict(model_wilson),
        "per_paper_affected_wilson": asdict(paper_wilson),
        "per_gene_entry_affected_wilson": asdict(gene_mention_wilson),
        "class_entry_totals": {
            "unchanged": sum(r.n_unchanged for r in resolved),
            "model_changed": sum(r.n_model_changed for r in resolved),
            "retired": sum(r.n_retired for r in resolved),
            "split": sum(r.n_split for r in resolved),
            "merged": sum(r.n_merged for r in resolved),
            "reassigned": sum(r.n_reassigned for r in resolved),
            "new_in_tair12": sum(r.n_new_in_tair12 for r in resolved),
            "not_found": sum(r.n_not_found for r in resolved),
        },
        "by_year": year_breakdown,
        "by_list_type": type_breakdown,
        "year_logistic_trend": trend,
    }
