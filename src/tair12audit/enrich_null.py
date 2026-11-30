"""Arm A4 redesign: annotated universe, matched random-deletion null, and effect-size endpoints."""

from __future__ import annotations

import json
import random
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from goatools.go_enrichment import GOEnrichmentStudy
from goatools.obo_parser import GODag
from scipy import stats

from tair12audit.enrich import (
    load_arabidopsis_gaf_associations,
    map_agis_to_tair12,
    sample_100_affected_lists,
    sample_100_unaffected_lists,
)
from tair12audit.history import A0Map
from tair12audit.stats import cluster_bootstrap_ci, wilson_ci

FDR = 0.05
TOP_K = 10


def _profile(goea: GOEnrichmentStudy, study: set[str]) -> dict[str, tuple[float, float]]:
    """GO term -> (raw p, BH q) for over-represented terms with >=1 study gene."""
    if not study:
        return {}
    res = goea.run_study(study, prt=None)
    return {
        str(r.GO): (float(r.p_uncorrected), float(r.p_fdr_bh))
        for r in res
        if getattr(r, "enrichment", "") == "e" and r.study_count >= 1
    }


def compare_profiles(a: dict[str, tuple[float, float]], b: dict[str, tuple[float, float]]) -> dict:
    """Binary and continuous discrepancy between two enrichment profiles."""
    sig_a = {t for t, (_, q) in a.items() if q < FDR}
    sig_b = {t for t, (_, q) in b.items() if q < FDR}
    top_a = [t for t, _ in sorted(a.items(), key=lambda kv: (kv[1][1], kv[1][0], kv[0]))[:TOP_K]]
    top_b = [t for t, _ in sorted(b.items(), key=lambda kv: (kv[1][1], kv[1][0], kv[0]))[:TOP_K]]
    union_top = set(top_a) | set(top_b)
    top_j = len(set(top_a) & set(top_b)) / len(union_top) if union_top else 1.0
    union_sig = sig_a | sig_b
    sig_j = len(sig_a & sig_b) / len(union_sig) if union_sig else 1.0
    crossing = len(sig_a ^ sig_b)
    near = (
        sum(1 for t in sig_a ^ sig_b if 0.01 <= min(a.get(t, (1, 1))[1], b.get(t, (1, 1))[1]) < FDR)
        if crossing
        else 0
    )
    terms = sorted(set(a) | set(b))
    if len(terms) >= 3:
        xa = [-np.log10(max(a.get(t, (1.0, 1.0))[0], 1e-300)) for t in terms]
        xb = [-np.log10(max(b.get(t, (1.0, 1.0))[0], 1e-300)) for t in terms]
        rho = float(stats.spearmanr(xa, xb).statistic)
    else:
        rho = 1.0
    return {
        "any_shift": top_j < 1.0 or crossing > 0,
        "top10_jaccard": top_j,
        "sig_jaccard": sig_j,
        "n_crossing": crossing,
        "n_crossing_q_0p01_to_0p05": near,
        "spearman_neglog10p": rho if np.isfinite(rho) else 1.0,
    }


def _norm(item: dict[str, Any]) -> set[str]:
    return {g.upper().split(".", 1)[0] for g in item["nuclear_agis"]}


def run_enrichment_null_audit(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
    seed: int = 20261204,
    null_reps: int = 20,
) -> dict[str, Any]:
    """Re-run Arm A4 with an annotated universe and a matched random-deletion null."""
    src = sources_cfg["sources"]
    godag = GODag(str(repo_root / src["go_basic_obo"]["local_path"]), prt=None)
    raw = load_arabidopsis_gaf_associations(
        repo_root / src["ebi_goa_arabidopsis"]["local_path"],
        repo_root / src["uniprot_up000006548_idmapping"]["local_path"],
    )
    kept = {
        a
        for a, s in a0_map.araport11_statuses.items()
        if s.status in {"unchanged", "model_changed"}
    }
    t12_genes = kept | set(a0_map.new_in_tair12)
    assoc_pub = {g: t for g, t in raw.items() if g in a0_map.araport11_statuses}
    assoc_t12 = {g: t for g, t in raw.items() if g in t12_genes}
    g_pub = GOEnrichmentStudy(set(assoc_pub), assoc_pub, godag, methods=["fdr_bh"], log=None)
    g_t12 = GOEnrichmentStudy(set(assoc_t12), assoc_t12, godag, methods=["fdr_bh"], log=None)

    members = json.loads((repo_root / "data/derived/a1/confirmatory_list_members.json").read_text())
    affected = sample_100_affected_lists(members, target_n=100, max_genes=500, seed=seed)
    controls = sample_100_unaffected_lists(members, target_n=100, max_genes=500, seed=seed)
    rng = random.Random(seed)
    rows: list[dict[str, Any]] = []

    for group, items in (("affected", affected), ("control", controls)):
        for item in items:
            s = _norm(item)
            s_t12 = map_agis_to_tair12(s, a0_map, drop_splits=False)
            base = _profile(g_pub, s & set(assoc_pub))
            full = compare_profiles(base, _profile(g_t12, s_t12 & set(assoc_t12)))
            row: dict[str, Any] = {
                "group": group,
                "paper_id": item["paper_id"],
                "n_study": len(s),
                "n_removed": len(s - s_t12),
                "n_removed_annotated": len((s - s_t12) & set(assoc_pub)),
                "full": full,
            }
            if group == "affected":
                fixed = compare_profiles(base, _profile(g_pub, s_t12 & set(assoc_pub)))
                pool = sorted(s & s_t12)
                k = len(s - s_t12)
                null = []
                for _ in range(null_reps):
                    if 0 < k < len(pool):
                        drop = set(rng.sample(pool, k))
                        null.append(
                            compare_profiles(base, _profile(g_pub, (s - drop) & set(assoc_pub)))
                        )
                row["fixed"] = fixed
                row["null"] = null
            rows.append(row)

    out_dir = repo_root / "data" / "derived" / "a4"
    (out_dir / "arm_a4_null_lists.json").write_text(json.dumps(rows) + "\n", encoding="utf-8")
    summary = summarize_null_audit(rows, seed=seed)
    summary.update(
        {
            "universe": "genes with >=1 GO annotation",
            "araport11_universe": len(assoc_pub),
            "tair12_universe": len(assoc_t12),
            "null_reps_per_list": null_reps,
        }
    )
    (out_dir / "arm_a4_null_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return {"summary": summary}


def summarize_null_audit(rows: list[dict[str, Any]], seed: int) -> dict[str, Any]:
    """Aggregate binary rates and paired observed-vs-null effect sizes."""

    def rate(sel: list[dict[str, Any]], key: str) -> dict[str, Any]:
        clusters: dict[str, list[int]] = defaultdict(list)
        for r in sel:
            clusters[r["paper_id"]].append(int(r[key]["any_shift"]))
        hits = sum(int(r[key]["any_shift"]) for r in sel)
        return {
            "wilson": asdict(wilson_ci(hits, len(sel))),
            "cluster_bootstrap": asdict(cluster_bootstrap_ci(clusters, seed=seed)),
        }

    aff = [r for r in rows if r["group"] == "affected"]
    ctl = [r for r in rows if r["group"] == "control"]
    paired = [r for r in aff if r["null"]]
    obs_sig = np.array([r["fixed"]["sig_jaccard"] for r in paired])
    null_sig = np.array([np.mean([n["sig_jaccard"] for n in r["null"]]) for r in paired])
    obs_rho = np.array([r["fixed"]["spearman_neglog10p"] for r in paired])
    null_rho = np.array([np.mean([n["spearman_neglog10p"] for n in r["null"]]) for r in paired])
    null_any = float(np.mean([n["any_shift"] for r in paired for n in r["null"]]))
    # per-list empirical position: share of null deletions at least as disruptive as observed
    exceed = [
        np.mean([n["sig_jaccard"] <= r["fixed"]["sig_jaccard"] for n in r["null"]]) for r in paired
    ]
    more_disruptive = sum(
        1 for r in paired if r["fixed"]["sig_jaccard"] < min(n["sig_jaccard"] for n in r["null"])
    )
    w = stats.wilcoxon(obs_sig, null_sig, zero_method="zsplit") if len(paired) >= 6 else None
    crossings = [r["fixed"]["n_crossing"] for r in aff]
    near = [r["fixed"]["n_crossing_q_0p01_to_0p05"] for r in aff]
    return {
        "n_affected_lists": len(aff),
        "n_control_lists": len(ctl),
        "affected_full_transition": rate(aff, "full"),
        "control_full_transition": rate(ctl, "full"),
        "affected_fixed_universe": rate(aff, "fixed"),
        "matched_null_any_shift_rate": round(null_any, 4),
        "n_lists_with_null": len(paired),
        "lists_removing_no_annotated_gene": sum(1 for r in aff if r["n_removed_annotated"] == 0),
        "median_removed_genes": float(np.median([r["n_removed"] for r in aff])),
        "fixed_sig_jaccard_median": round(float(np.median(obs_sig)), 4),
        "null_sig_jaccard_median": round(float(np.median(null_sig)), 4),
        "fixed_spearman_median": round(float(np.median(obs_rho)), 4),
        "null_spearman_median": round(float(np.median(null_rho)), 4),
        "wilcoxon_observed_vs_null_sig_jaccard_p": float(w.pvalue) if w is not None else None,
        "median_null_share_at_least_as_disruptive": round(float(np.median(exceed)), 4),
        "lists_more_disruptive_than_all_null_draws": more_disruptive,
        "fixed_crossings_median": float(np.median(crossings)),
        "fixed_crossings_share_with_q_0p01_to_0p05": round(sum(near) / max(sum(crossings), 1), 4),
    }
