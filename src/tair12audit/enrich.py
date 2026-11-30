"""Arm A4: Offline Gene Ontology enrichment consequence audit (goatools, BH FDR)."""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from goatools.go_enrichment import GOEnrichmentStudy
from goatools.obo_parser import GODag

from tair12audit.history import A0Map
from tair12audit.stats import cluster_bootstrap_ci, wilson_ci

EXACT_NUC_RE = re.compile(r"^(AT[1-5]G\d{4,5})(?:\.\d+)?$", re.IGNORECASE)


def load_arabidopsis_gaf_associations(
    gaf_gz: Path,
    uniprot_idmapping_gz: Path | None = None,
) -> dict[str, set[str]]:
    """Build nuclear AGI -> set[GO_ID] dictionary from EBI GOA Arabidopsis GAF 2.2."""
    acc_to_agis: dict[str, set[str]] = defaultdict(set)
    if uniprot_idmapping_gz is not None and uniprot_idmapping_gz.exists():
        with gzip.open(uniprot_idmapping_gz, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t", 2)
                if len(parts) == 3 and parts[1] in {"Gene_OrderedLocusName", "Araport", "TAIR"}:
                    for tok in re.split(r"[;\s,]+", parts[2].strip()):
                        m = EXACT_NUC_RE.match(tok)
                        if m:
                            acc_to_agis[parts[0]].add(m.group(1).upper())

    assoc: dict[str, set[str]] = defaultdict(set)
    with gzip.open(gaf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 11:
                continue
            qualifier = p[3].upper()
            if "NOT" in qualifier.split("|"):
                continue
            go_id = p[4].strip()
            if not go_id.startswith("GO:"):
                continue
            agis = set(acc_to_agis.get(p[1].strip(), set()))
            if not agis:
                for syn in p[10].split("|"):
                    m = EXACT_NUC_RE.match(syn.strip())
                    if m:
                        agis.add(m.group(1).upper())
            for agi in agis:
                assoc[agi].add(go_id)
    return dict(assoc)


def map_agis_to_tair12(
    agis: set[str] | list[str],
    a0_map: A0Map,
    drop_splits: bool = False,
) -> set[str]:
    """Map nuclear AGIs from pre-TAIR12 identifiers to TAIR12 under pre-registered rule."""
    mapped: set[str] = set()
    for raw in agis:
        agi = raw.upper().split(".", 1)[0]
        st = a0_map.classify(agi)
        if st.status in {"unchanged", "model_changed", "new_in_tair12"}:
            mapped.add(agi)
        elif st.status == "merged":
            for tgt in st.targets:
                if EXACT_NUC_RE.match(tgt):
                    mapped.add(tgt.upper())
        elif st.status == "split" and not drop_splits:
            for tgt in st.targets:
                if EXACT_NUC_RE.match(tgt):
                    mapped.add(tgt.upper())
    return mapped


def _extract_ranked_and_sig(
    goea_results: list[Any],
    fdr_alpha: float = 0.05,
    top_k: int = 10,
) -> tuple[list[str], set[str]]:
    enriched = [
        r for r in goea_results if getattr(r, "enrichment", "") == "e" and r.study_count >= 1
    ]
    enriched.sort(key=lambda r: (float(r.p_fdr_bh), float(r.p_uncorrected), str(r.GO)))
    top_terms = [str(r.GO) for r in enriched[:top_k]]
    sig_terms = {str(r.GO) for r in enriched if float(r.p_fdr_bh) < fdr_alpha}
    return top_terms, sig_terms


def compare_enrichment_pair(
    study_pub: set[str],
    study_t12: set[str],
    goea_pub: GOEnrichmentStudy,
    goea_t12: GOEnrichmentStudy,
    fdr_alpha: float = 0.05,
    top_k: int = 10,
) -> dict[str, Any]:
    """Compare enriched GO terms between published identifiers and TAIR12-mapped identifiers."""
    res_pub = goea_pub.run_study(study_pub, prt=None) if study_pub else []
    res_t12 = goea_t12.run_study(study_t12, prt=None) if study_t12 else []
    top_pub, sig_pub = _extract_ranked_and_sig(res_pub, fdr_alpha=fdr_alpha, top_k=top_k)
    top_t12, sig_t12 = _extract_ranked_and_sig(res_t12, fdr_alpha=fdr_alpha, top_k=top_k)

    union_top = set(top_pub) | set(top_t12)
    jaccard = (len(set(top_pub) & set(top_t12)) / len(union_top)) if union_top else 1.0
    lost = sig_pub - sig_t12
    gained = sig_t12 - sig_pub
    crossing = len(lost) + len(gained)
    return {
        "n_study_pub": len(study_pub),
        "n_study_tair12": len(study_t12),
        "n_sig_pub_fdr05": len(sig_pub),
        "n_sig_tair12_fdr05": len(sig_t12),
        "n_lost_fdr05": len(lost),
        "n_gained_fdr05": len(gained),
        "n_crossing_fdr05": crossing,
        "top10_jaccard": round(jaccard, 6),
        "top10_changed": jaccard < 1.0,
        "fdr05_crossed": crossing > 0,
        "any_enrichment_shift": (jaccard < 1.0) or (crossing > 0),
    }


def sample_100_affected_lists(
    list_members: list[dict[str, Any]],
    target_n: int = 100,
    max_genes: int = 500,
    seed: int = 20261204,
) -> list[dict[str, Any]]:
    """Stratified random sample of affected primary-ID gene lists across publication years."""
    primary_pool = [
        it
        for it in list_members
        if it.get("is_primary_id_column")
        and it.get("is_affected")
        and 10 <= int(it["n_nuclear_agis"]) <= max_genes
    ]
    if len(primary_pool) < target_n:
        # Include >500-gene affected primary-ID lists only if <=500 pool has <100 lists
        extra_pool = [
            it
            for it in list_members
            if it.get("is_primary_id_column")
            and it.get("is_affected")
            and int(it["n_nuclear_agis"]) > max_genes
        ]
        pool = primary_pool + extra_pool
    else:
        pool = primary_pool

    by_year: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for item in pool:
        by_year[int(item["pub_year"])].append(item)

    rng = np.random.default_rng(seed)
    shuffled: dict[int, list[dict[str, Any]]] = {}
    for yr in sorted(by_year):
        bucket = by_year[yr]
        perm = rng.permutation(len(bucket))
        shuffled[yr] = [bucket[int(i)] for i in perm]

    sampled: list[dict[str, Any]] = []
    max_len = max((len(v) for v in shuffled.values()), default=0)
    for idx in range(max_len):
        for yr in sorted(shuffled):
            if len(sampled) >= target_n:
                return sampled
            if idx < len(shuffled[yr]):
                sampled.append(shuffled[yr][idx])
    return sampled


def sample_100_unaffected_lists(
    list_members: list[dict[str, Any]],
    target_n: int = 100,
    max_genes: int = 500,
    seed: int = 20261204,
) -> list[dict[str, Any]]:
    """Stratified random sample of unaffected primary-ID control lists across years."""
    pool = [
        it
        for it in list_members
        if it.get("is_primary_id_column")
        and not it.get("is_affected")
        and 10 <= int(it["n_nuclear_agis"]) <= max_genes
    ]
    by_year: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for item in pool:
        by_year[int(item["pub_year"])].append(item)

    rng = np.random.default_rng(seed)
    shuffled: dict[int, list[dict[str, Any]]] = {}
    for yr in sorted(by_year):
        bucket = by_year[yr]
        perm = rng.permutation(len(bucket))
        shuffled[yr] = [bucket[int(i)] for i in perm]

    sampled: list[dict[str, Any]] = []
    max_len = max((len(v) for v in shuffled.values()), default=0)
    for idx in range(max_len):
        for yr in sorted(shuffled):
            if len(sampled) >= target_n:
                return sampled
            if idx < len(shuffled[yr]):
                sampled.append(shuffled[yr][idx])
    return sampled


def _summarize_enrichment_runs(
    rows: list[dict[str, Any]],
    key_prefix: str,
    seed: int = 20261204,
) -> dict[str, Any]:
    tot = len(rows)
    any_shift = sum(1 for r in rows if r[f"{key_prefix}_any_shift"])
    fdr_cross = sum(1 for r in rows if r[f"{key_prefix}_n_crossing_fdr05"] > 0)
    top10_chg = sum(1 for r in rows if r[f"{key_prefix}_top10_jaccard"] < 1.0)
    jaccards = [float(r[f"{key_prefix}_top10_jaccard"]) for r in rows]
    crossings = [int(r[f"{key_prefix}_n_crossing_fdr05"]) for r in rows]

    by_paper_any: dict[str, list[int]] = defaultdict(list)
    by_paper_fdr: dict[str, list[int]] = defaultdict(list)
    for r in rows:
        by_paper_any[r["paper_id"]].append(1 if r[f"{key_prefix}_any_shift"] else 0)
        by_paper_fdr[r["paper_id"]].append(1 if r[f"{key_prefix}_n_crossing_fdr05"] > 0 else 0)

    return {
        "n_lists": tot,
        "n_papers": len(by_paper_any),
        "any_shift_wilson": asdict(wilson_ci(any_shift, tot)),
        "any_shift_cluster_bootstrap": asdict(cluster_bootstrap_ci(by_paper_any, seed=seed)),
        "fdr05_crossing_wilson": asdict(wilson_ci(fdr_cross, tot)),
        "fdr05_crossing_cluster_bootstrap": asdict(cluster_bootstrap_ci(by_paper_fdr, seed=seed)),
        "top10_changed_wilson": asdict(wilson_ci(top10_chg, tot)),
        "top10_jaccard_median": round(float(np.median(jaccards)), 4) if jaccards else 1.0,
        "top10_jaccard_iqr": [
            round(float(np.percentile(jaccards, 25)), 4) if jaccards else 1.0,
            round(float(np.percentile(jaccards, 75)), 4) if jaccards else 1.0,
        ],
        "fdr05_crossings_median": float(np.median(crossings)) if crossings else 0.0,
        "fdr05_crossings_max": int(max(crossings)) if crossings else 0,
    }


def run_enrichment_consequence_audit(
    sampled_lists: list[dict[str, Any]],
    obo_path: Path,
    gaf_gz: Path,
    uniprot_idmapping_gz: Path,
    a0_map: A0Map,
    out_dir: Path,
    seed: int = 20261204,
    unaffected_control_lists: list[dict[str, Any]] | None = None,
    repo_root: Path | None = None,
) -> dict[str, Any]:
    """Execute Arm A4 offline GO enrichment comparison across sampled affected & control lists."""
    godag = GODag(str(obo_path), prt=None)
    raw_assoc = load_arabidopsis_gaf_associations(gaf_gz, uniprot_idmapping_gz)

    pop_pub = set(a0_map.araport11_statuses)
    assoc_pub = {g: terms for g, terms in raw_assoc.items() if g in pop_pub}

    pop_t12 = {
        agi
        for agi, st in a0_map.araport11_statuses.items()
        if st.status in {"unchanged", "model_changed"}
    } | set(a0_map.new_in_tair12)
    assoc_t12_prim: dict[str, set[str]] = defaultdict(set)
    assoc_t12_drop: dict[str, set[str]] = defaultdict(set)
    for g, terms in raw_assoc.items():
        for tgt in map_agis_to_tair12([g], a0_map, drop_splits=False):
            if tgt in pop_t12:
                assoc_t12_prim[tgt].update(terms)
        for tgt in map_agis_to_tair12([g], a0_map, drop_splits=True):
            if tgt in pop_t12:
                assoc_t12_drop[tgt].update(terms)

    goea_pub = GOEnrichmentStudy(pop_pub, assoc_pub, godag, methods=["fdr_bh"], log=None)
    goea_t12_p = GOEnrichmentStudy(
        pop_t12, dict(assoc_t12_prim), godag, methods=["fdr_bh"], log=None
    )
    has_splits = dict(assoc_t12_drop) != dict(assoc_t12_prim)
    goea_t12_d = (
        GOEnrichmentStudy(pop_t12, dict(assoc_t12_drop), godag, methods=["fdr_bh"], log=None)
        if has_splits
        else goea_t12_p
    )

    per_list_rows: list[dict[str, Any]] = []
    for item in sampled_lists:
        s_pub = {g.upper().split(".", 1)[0] for g in item["nuclear_agis"]}
        s_t12_p = map_agis_to_tair12(s_pub, a0_map, drop_splits=False)
        s_t12_d = map_agis_to_tair12(s_pub, a0_map, drop_splits=True)

        cmp_prim = compare_enrichment_pair(s_pub, s_t12_p, goea_pub, goea_t12_p)
        cmp_drop = (
            compare_enrichment_pair(s_pub, s_t12_d, goea_pub, goea_t12_d)
            if (has_splits or s_t12_d != s_t12_p)
            else cmp_prim
        )
        cmp_fixed = compare_enrichment_pair(s_pub, s_t12_p, goea_pub, goea_pub)

        per_list_rows.append(
            {
                "paper_id": item["paper_id"],
                "pmcid": item["pmcid"],
                "pub_year": item["pub_year"],
                "source_file": item["source_file"],
                "sheet_or_table": item["sheet_or_table"],
                "column_index": item["column_index"],
                "n_study_pub": cmp_prim["n_study_pub"],
                "n_study_tair12": cmp_prim["n_study_tair12"],
                "n_sig_pub_fdr05": cmp_prim["n_sig_pub_fdr05"],
                "n_sig_tair12_fdr05": cmp_prim["n_sig_tair12_fdr05"],
                "prim_top10_jaccard": cmp_prim["top10_jaccard"],
                "prim_n_lost_fdr05": cmp_prim["n_lost_fdr05"],
                "prim_n_gained_fdr05": cmp_prim["n_gained_fdr05"],
                "prim_n_crossing_fdr05": cmp_prim["n_crossing_fdr05"],
                "prim_any_shift": cmp_prim["any_enrichment_shift"],
                "dropsplit_top10_jaccard": cmp_drop["top10_jaccard"],
                "dropsplit_n_crossing_fdr05": cmp_drop["n_crossing_fdr05"],
                "dropsplit_any_shift": cmp_drop["any_enrichment_shift"],
                "fixedbg_top10_jaccard": cmp_fixed["top10_jaccard"],
                "fixedbg_n_crossing_fdr05": cmp_fixed["n_crossing_fdr05"],
                "fixedbg_any_shift": cmp_fixed["any_enrichment_shift"],
            }
        )

    ctrl_rows: list[dict[str, Any]] = []
    for item in unaffected_control_lists or []:
        s_pub = {g.upper().split(".", 1)[0] for g in item["nuclear_agis"]}
        s_t12 = map_agis_to_tair12(s_pub, a0_map, drop_splits=False)
        cmp_c = compare_enrichment_pair(s_pub, s_t12, goea_pub, goea_t12_p)
        ctrl_rows.append(
            {
                "paper_id": item["paper_id"],
                "ctrl_top10_jaccard": cmp_c["top10_jaccard"],
                "ctrl_n_crossing_fdr05": cmp_c["n_crossing_fdr05"],
                "ctrl_any_shift": cmp_c["any_enrichment_shift"],
            }
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "arm_a4_enrichment_lists.tsv"
    if per_list_rows:
        with tsv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(per_list_rows[0].keys()), delimiter="\t")
            writer.writeheader()
            writer.writerows(per_list_rows)

    obo_rel = (
        str(obo_path.relative_to(repo_root))
        if repo_root and obo_path.is_relative_to(repo_root)
        else str(obo_path)
    )
    gaf_rel = (
        str(gaf_gz.relative_to(repo_root))
        if repo_root and gaf_gz.is_relative_to(repo_root)
        else str(gaf_gz)
    )

    summary: dict[str, Any] = {
        "random_seed": seed,
        "go_obo": obo_rel,
        "gaf_file": gaf_rel,
        "araport11_pop_size": len(pop_pub),
        "araport11_annotated_genes": len(assoc_pub),
        "tair12_pop_size": len(pop_t12),
        "tair12_annotated_genes": len(assoc_t12_prim),
        "primary_rule": _summarize_enrichment_runs(per_list_rows, "prim", seed=seed),
        "sensitivity_drop_splits": _summarize_enrichment_runs(
            per_list_rows, "dropsplit", seed=seed
        ),
        "sensitivity_query_only_fixed_background": _summarize_enrichment_runs(
            per_list_rows, "fixedbg", seed=seed
        ),
    }
    if ctrl_rows:
        summary["unaffected_controls_primary_rule"] = _summarize_enrichment_runs(
            ctrl_rows, "ctrl", seed=seed
        )
    (out_dir / "arm_a4_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    return summary
