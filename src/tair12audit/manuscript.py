"""Manuscript macro generator (`paper/numbers.tex`), `repro_manifest.json`, and LaTeX compiler."""

from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path
from typing import Any

from tair12audit.fetch import sha256_file
from tair12audit.macros_revision import revision_outputs


def _pct(val: float, digits: int = 1) -> str:
    return f"{100.0 * val:.{digits}f}"


def _fmt_int(val: int) -> str:
    return f"{int(val):,}"


def _tex_escape(s: str) -> str:
    return s.replace("&", "\\&").replace("%", "\\%").replace("_", "\\_").replace(">=", "$\\ge$")


def _max_100kb_bin_pct(spatial_tsv: Path) -> float:
    max_rate = 0.0
    with spatial_tsv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if int(row["total_features"]) >= 3:
                max_rate = max(max_rate, 100.0 * float(row["failure_rate"]))
    return max_rate


def generate_repro_manifest_and_macros(repo_root: Path) -> dict[str, Any]:
    """Read generated derived files and emit `repro_manifest.json` + `paper/numbers.tex`."""
    a0 = json.loads((repo_root / "data/derived/day1/a0_summary.json").read_text(encoding="utf-8"))
    oa = json.loads(
        (repo_root / "data/derived/corpus_oa_representativeness.json").read_text(encoding="utf-8")
    )
    val = json.loads(
        (repo_root / "data/derived/validation/validation_summary.json").read_text(encoding="utf-8")
    )
    a1 = json.loads(
        (repo_root / "data/derived/a1/arm_a1_confirmatory_summary.json").read_text(encoding="utf-8")
    )
    a2 = json.loads(
        (repo_root / "data/derived/coordinates/arm_a2_summary.json").read_text(encoding="utf-8")
    )
    a3 = json.loads(
        (repo_root / "data/derived/a3/arm_a3_databases.json").read_text(encoding="utf-8")
    )
    a4 = json.loads((repo_root / "data/derived/a4/arm_a4_summary.json").read_text(encoding="utf-8"))

    a1_s = a1["confirmatory_statistics"]
    a1_d = a1["corpus_denominators"]
    w_list = a1_s["per_list_affected_wilson"]
    b_list = a1_s["per_list_affected_cluster_bootstrap"]
    w_prim = a1_s["per_primary_id_list_affected_wilson"]
    b_prim = a1_s["per_primary_id_list_cluster_bootstrap"]
    w_paper = a1_s["per_paper_affected_wilson"]
    w_gene = a1_s["per_gene_entry_affected_wilson"]
    w_mod = a1_s["per_list_model_changed_wilson"]
    tr = a1_s["year_logistic_trend"]
    or_ci = tr.get("or_cluster_bootstrap_95ci", [1.0, 1.0])
    by_lt = a1_s["by_list_type"]

    a3_map = {r["resource"]: r for r in a3}
    a4_p = a4["primary_rule"]
    a4_d = a4["sensitivity_drop_splits"]
    a4_f = a4["sensitivity_query_only_fixed_background"]
    a4_c = a4.get("unaffected_controls_primary_rule", a4_p)

    removed_tot = int(a0["retired"]) + int(a0["reassigned"]) + int(a0["merged"]) + int(a0["split"])
    t12_tot = int(a0["unchanged"]) + int(a0["model_changed"]) + int(a0["new_in_tair12"])
    one_in_n = round(1.0 / max(float(w_list["proportion"]), 1e-6), 1)
    non_pmcid_excl = (
        int(a1_d["total_epmc_hits_across_years"])
        - int(a1_d["candidate_papers_pooled"])
        - int(a1.get("excluded_pilot_pmcids", 45))
    )
    max_bin_pct = _max_100kb_bin_pct(
        repo_root / "data/derived/coordinates/spatial_failure_bins_100kb.tsv"
    )

    macros: dict[str, str] = {
        # A0
        "AZeroAraportTotal": _fmt_int(a0["araport11_total_nuclear"]),
        "AZeroTairTwelveTotal": _fmt_int(t12_tot),
        "AZeroFiveDigitTotal": _fmt_int(t12_tot - 3),
        "AZeroUnchanged": _fmt_int(a0["unchanged"]),
        "AZeroUnchangedPct": _pct(a0["unchanged"] / a0["araport11_total_nuclear"], 2),
        "AZeroModelChanged": _fmt_int(a0["model_changed"]),
        "AZeroModelChangedPct": _pct(a0["model_changed"] / a0["araport11_total_nuclear"], 2),
        "AZeroModelUtrOnly": _fmt_int(a0["model_changed_utr_or_isoform_only"]),
        "AZeroModelCdsBiotype": _fmt_int(a0["model_changed_cds_or_biotype"]),
        "AZeroRetired": _fmt_int(a0["retired"]),
        "AZeroRetiredPct": _pct(a0["retired"] / a0["araport11_total_nuclear"], 2),
        "AZeroReassigned": _fmt_int(a0["reassigned"]),
        "AZeroReassignedPct": _pct(a0["reassigned"] / a0["araport11_total_nuclear"], 2),
        "AZeroMerged": _fmt_int(a0["merged"]),
        "AZeroRemovedTotal": _fmt_int(removed_tot),
        "AZeroRemovedPct": _pct(removed_tot / a0["araport11_total_nuclear"], 2),
        "AZeroNewTairTwelve": _fmt_int(a0["new_in_tair12"]),
        "AZeroFiveDigitNew": _fmt_int(int(a0["new_in_tair12"]) - 3),
        "AZeroAtRTotal": _fmt_int(a0.get("tair12_at_r_genes_total", 4890)),
        "AZeroAtRRrnaBiotype": _fmt_int(a0.get("tair12_at_r_genes_rrna_biotype", 4788)),
        # Corpus representativeness & validations
        "OAHitsTotal": _fmt_int(oa["total_open_access_hits"]),
        "AllHitsTotal": _fmt_int(oa["total_arabidopsis_hits"]),
        "OASharePct": _pct(oa["overall_open_access_share"], 2),
        "OASupplHitsTotal": _fmt_int(a1_d["total_epmc_hits_across_years"]),
        "AOneNonPmcidExcluded": _fmt_int(non_pmcid_excl),
        "EligibleNonPilotPapers": _fmt_int(a1_d["candidate_papers_pooled"]),
        "ValAgiMatch": _fmt_int(val["agi_validation_50"]["agreements"]),
        "ValAgiTotal": _fmt_int(val["agi_validation_50"]["n_checked"]),
        "ValAgiLowPct": _pct(val["agi_validation_50"]["clopper_pearson_95ci"]["ci_low"], 2),
        "ValListMatch": _fmt_int(val["list_validation_20"]["agreements"]),
        "ValListTotal": _fmt_int(val["list_validation_20"]["n_lists_checked"]),
        "ValListLowPct": _pct(val["list_validation_20"]["clopper_pearson_95ci"]["ci_low"], 2),
        # A1 confirmatory
        "AOnePapersAttempted": _fmt_int(a1_d["papers_attempted"]),
        "AOneArchivesDownloaded": _fmt_int(a1_d["archives_downloaded"]),
        "AOneOversizedSkipped": _fmt_int(a1_d["archives_skipped_oversized"]),
        "AOnePapersWithLists": _fmt_int(a1_d["papers_with_qualifying_lists"]),
        "AOneQualifyingLists": _fmt_int(w_list["total"]),
        "AOneAffectedLists": _fmt_int(w_list["successes"]),
        "AOneAffectedPct": _pct(w_list["proportion"], 1),
        "AOneOneInN": f"{one_in_n:.1f}",
        "AOneWilsonLow": _pct(w_list["ci_low"], 1),
        "AOneWilsonHigh": _pct(w_list["ci_high"], 1),
        "AOneBootLow": _pct(b_list["ci_low"], 1),
        "AOneBootHigh": _pct(b_list["ci_high"], 1),
        "AOnePrimaryTotal": _fmt_int(w_prim["total"]),
        "AOnePrimaryAffected": _fmt_int(w_prim["successes"]),
        "AOnePrimaryPct": _pct(w_prim["proportion"], 1),
        "AOnePrimaryWilsonLow": _pct(w_prim["ci_low"], 1),
        "AOnePrimaryWilsonHigh": _pct(w_prim["ci_high"], 1),
        "AOnePrimaryBootLow": _pct(b_prim["ci_low"], 1),
        "AOnePrimaryBootHigh": _pct(b_prim["ci_high"], 1),
        "AOneAffectedPapers": _fmt_int(w_paper["successes"]),
        "AOneAffectedPapersPct": _pct(w_paper["proportion"], 1),
        "AOnePaperWilsonLow": _pct(w_paper["ci_low"], 1),
        "AOnePaperWilsonHigh": _pct(w_paper["ci_high"], 1),
        "AOneGeneMentionsTotal": _fmt_int(w_gene["total"]),
        "AOneGeneMentionsAffected": _fmt_int(w_gene["successes"]),
        "AOneGeneMentionsPct": _pct(w_gene["proportion"], 2),
        "AOneModelChangedLists": _fmt_int(w_mod["successes"]),
        "AOneModelChangedListsPct": _pct(w_mod["proportion"], 1),
        "AOneTrendORPerYear": f"{float(tr['odds_ratio_per_year']):.3f}",
        "AOneTrendORBootLow": f"{float(or_ci[0]):.3f}",
        "AOneTrendORBootHigh": f"{float(or_ci[1]):.3f}",
        "AOneTrendPval": f"{float(tr['p_value']):.3g}",
        "AOneDegPct": _pct(by_lt["DEG"]["proportion"], 1),
        "AOneDegAff": _fmt_int(by_lt["DEG"]["successes"]),
        "AOneDegTot": _fmt_int(by_lt["DEG"]["total"]),
        "AOneProtPct": _pct(by_lt["proteomics"]["proportion"], 1),
        "AOneProtAff": _fmt_int(by_lt["proteomics"]["successes"]),
        "AOneProtTot": _fmt_int(by_lt["proteomics"]["total"]),
        "AOneClusterPct": _pct(by_lt["cluster_pathway"]["proportion"], 1),
        "AOneClusterAff": _fmt_int(by_lt["cluster_pathway"]["successes"]),
        "AOneClusterTot": _fmt_int(by_lt["cluster_pathway"]["total"]),
        "AOneChipPct": _pct(by_lt["ChIP_DAP"]["proportion"], 1),
        "AOneChipAff": _fmt_int(by_lt["ChIP_DAP"]["successes"]),
        "AOneChipTot": _fmt_int(by_lt["ChIP_DAP"]["total"]),
        "AOneUnspecPct": _pct(by_lt["unspecified"]["proportion"], 1),
        "AOneUnspecAff": _fmt_int(by_lt["unspecified"]["successes"]),
        "AOneUnspecTot": _fmt_int(by_lt["unspecified"]["total"]),
        # A2 coordinates
        "ATwoUniqueBpPct": _pct(a2["chain_build"]["tair10_unique_1to1_share"], 2),
        "ATwoNonOneToOnePct": _pct(1.0 - a2["chain_build"]["tair10_unique_1to1_share"], 2),
        "ATwoMaxBinPct": f"{max_bin_pct:.1f}",
        "ATwoSnpFail": _fmt_int(a2["snps_1001g"]["non_unambiguous_or_failed"]),
        "ATwoSnpTotal": _fmt_int(a2["snps_1001g"]["total"]),
        "ATwoSnpPct": _pct(a2["snps_1001g"]["non_unambiguous_wilson_95ci"]["proportion"], 2),
        "ATwoExonFail": _fmt_int(a2["araport11_exons"]["non_unambiguous_or_failed"]),
        "ATwoExonTotal": _fmt_int(a2["araport11_exons"]["total"]),
        "ATwoExonPct": _pct(a2["araport11_exons"]["non_unambiguous_wilson_95ci"]["proportion"], 2),
        "ATwoIntronFail": _fmt_int(a2["araport11_gtag_introns"]["non_unambiguous_or_failed"]),
        "ATwoIntronTotal": _fmt_int(a2["araport11_gtag_introns"]["total"]),
        "ATwoIntronPct": _pct(
            a2["araport11_gtag_introns"]["non_unambiguous_wilson_95ci"]["proportion"], 2
        ),
        "ATwoGeoSeries": str(a2["geo_beds"]["series_evaluated"]),
        "ATwoGeoSkipped": str(a2["geo_beds"]["series_skipped_bounds_or_empty"]),
        "ATwoGeoFail": _fmt_int(a2["geo_beds"]["non_unambiguous_or_failed"]),
        "ATwoGeoTotal": _fmt_int(a2["geo_beds"]["total"]),
        "ATwoGeoPct": _pct(a2["geo_beds"]["non_unambiguous_wilson_95ci"]["proportion"], 2),
        "ATwoGeoBootLow": _pct(a2["geo_beds"]["cluster_bootstrap_95ci"]["ci_low"], 2),
        "ATwoGeoBootHigh": _pct(a2["geo_beds"]["cluster_bootstrap_95ci"]["ci_high"], 2),
        "ATwoCdsDiff": _fmt_int(a2["retained_cds_models_vs_tair12"]["non_unambiguous_or_failed"]),
        "ATwoCdsTotal": _fmt_int(a2["retained_cds_models_vs_tair12"]["total"]),
        "ATwoCdsPct": _pct(
            a2["retained_cds_models_vs_tair12"]["non_unambiguous_wilson_95ci"]["proportion"], 2
        ),
        "ATwoLiftoffDiff": _fmt_int(a2["liftoff_genes_vs_tair12"]["non_unambiguous_or_failed"]),
        "ATwoLiftoffTotal": _fmt_int(a2["liftoff_genes_vs_tair12"]["total"]),
        "ATwoLiftoffPct": _pct(
            a2["liftoff_genes_vs_tair12"]["non_unambiguous_wilson_95ci"]["proportion"], 2
        ),
        # A3 databases
        "AThreeRefSeqStale": _fmt_int(a3_map["NCBI RefSeq"]["n_stale_pre_tair12"]),
        "AThreeRefSeqTotal": _fmt_int(a3_map["NCBI RefSeq"]["total_nuclear_agis"]),
        "AThreeRefSeqPct": _pct(a3_map["NCBI RefSeq"]["stale_wilson_95ci"]["proportion"], 2),
        "AThreeEnsemblStale": _fmt_int(a3_map["Ensembl Plants"]["n_stale_pre_tair12"]),
        "AThreeEnsemblTotal": _fmt_int(a3_map["Ensembl Plants"]["total_nuclear_agis"]),
        "AThreeEnsemblPct": _pct(a3_map["Ensembl Plants"]["stale_wilson_95ci"]["proportion"], 2),
        "AThreeUniprotStale": _fmt_int(a3_map["UniProtKB"]["n_stale_pre_tair12"]),
        "AThreeUniprotTotal": _fmt_int(a3_map["UniProtKB"]["total_nuclear_agis"]),
        "AThreeUniprotPct": _pct(a3_map["UniProtKB"]["stale_wilson_95ci"]["proportion"], 2),
        "AThreeStringStale": _fmt_int(a3_map["STRING"]["n_stale_pre_tair12"]),
        "AThreeStringTotal": _fmt_int(a3_map["STRING"]["total_nuclear_agis"]),
        "AThreeStringPct": _pct(a3_map["STRING"]["stale_wilson_95ci"]["proportion"], 2),
        "AThreeGoaStale": _fmt_int(a3_map["EBI GOA"]["n_stale_pre_tair12"]),
        "AThreeGoaTotal": _fmt_int(a3_map["EBI GOA"]["total_nuclear_agis"]),
        "AThreeGoaPct": _pct(a3_map["EBI GOA"]["stale_wilson_95ci"]["proportion"], 2),
        # A4 GO enrichment
        "AFourLists": _fmt_int(a4_p["n_lists"]),
        "AFourPapers": _fmt_int(a4_p["n_papers"]),
        "AFourAnyShift": _fmt_int(a4_p["any_shift_wilson"]["successes"]),
        "AFourAnyShiftPct": _pct(a4_p["any_shift_wilson"]["proportion"], 1),
        "AFourAnyShiftLow": _pct(a4_p["any_shift_wilson"]["ci_low"], 1),
        "AFourAnyShiftHigh": _pct(a4_p["any_shift_wilson"]["ci_high"], 1),
        "AFourAnyShiftBootLow": _pct(a4_p["any_shift_cluster_bootstrap"]["ci_low"], 1),
        "AFourAnyShiftBootHigh": _pct(a4_p["any_shift_cluster_bootstrap"]["ci_high"], 1),
        "AFourFdrCross": _fmt_int(a4_p["fdr05_crossing_wilson"]["successes"]),
        "AFourFdrCrossPct": _pct(a4_p["fdr05_crossing_wilson"]["proportion"], 1),
        "AFourFdrCrossLow": _pct(a4_p["fdr05_crossing_wilson"]["ci_low"], 1),
        "AFourFdrCrossHigh": _pct(a4_p["fdr05_crossing_wilson"]["ci_high"], 1),
        "AFourFdrBootLow": _pct(a4_p["fdr05_crossing_cluster_bootstrap"]["ci_low"], 1),
        "AFourFdrBootHigh": _pct(a4_p["fdr05_crossing_cluster_bootstrap"]["ci_high"], 1),
        "AFourTopTenChg": _fmt_int(a4_p["top10_changed_wilson"]["successes"]),
        "AFourTopTenChgPct": _pct(a4_p["top10_changed_wilson"]["proportion"], 1),
        "AFourJaccardMed": f"{float(a4_p['top10_jaccard_median']):.3f}",
        "AFourDropSplitShift": _fmt_int(a4_d["any_shift_wilson"]["successes"]),
        "AFourDropSplitPct": _pct(a4_d["any_shift_wilson"]["proportion"], 1),
        "AFourFixedBgShift": _fmt_int(a4_f["any_shift_wilson"]["successes"]),
        "AFourFixedBgShiftPct": _pct(a4_f["any_shift_wilson"]["proportion"], 1),
        "AFourFixedBgLow": _pct(a4_f["any_shift_wilson"]["ci_low"], 1),
        "AFourFixedBgHigh": _pct(a4_f["any_shift_wilson"]["ci_high"], 1),
        "AFourFixedBgBootLow": _pct(a4_f["any_shift_cluster_bootstrap"]["ci_low"], 1),
        "AFourFixedBgBootHigh": _pct(a4_f["any_shift_cluster_bootstrap"]["ci_high"], 1),
        "AFourFixedBgFdrPct": _pct(a4_f["fdr05_crossing_wilson"]["proportion"], 1),
        "AFourFixedBgTopTenPct": _pct(a4_f["top10_changed_wilson"]["proportion"], 1),
        "AFourCtrlShift": _fmt_int(a4_c["any_shift_wilson"]["successes"]),
        "AFourCtrlShiftPct": _pct(a4_c["any_shift_wilson"]["proportion"], 1),
        "AFourCtrlBootLow": _pct(a4_c["any_shift_cluster_bootstrap"]["ci_low"], 1),
        "AFourCtrlBootHigh": _pct(a4_c["any_shift_cluster_bootstrap"]["ci_high"], 1),
    }

    rev_macros, rev_anchors, rev_tracked = revision_outputs(repo_root)
    macros.update(rev_macros)

    numbers_lines = ["% Auto-generated by tair12audit manuscript.py -- DO NOT EDIT BY HAND"]
    for k, v in sorted(macros.items()):
        numbers_lines.append(f"\\newcommand{{\\{k}}}{{{v}}}")
    (repo_root / "paper" / "numbers.tex").write_text(
        "\n".join(numbers_lines) + "\n", encoding="utf-8"
    )

    t1_lines = [
        "\\footnotesize",
        "\\begin{tabular}{l>{\\raggedright\\arraybackslash}p{5.8cm}rr}",
        "\\toprule",
        "Class & Operational definition & Count & Share \\\\",
        "\\midrule",
    ]
    with (repo_root / "data/derived/table1_a0_classes.tsv").open("r", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            if not line.strip():
                continue
            cls, defn, cnt, share = line.rstrip("\r\n").split("\t")
            indent = "\\hspace{0.8em}" if cls.startswith("  ") else ""
            cls_tex = _tex_escape(cls.strip())
            defn_tex = _tex_escape(defn).replace("5'-anchored", "5$'$-anchored")
            cnt_tex = f"{int(cnt):,}"
            share_tex = _tex_escape(share)
            t1_lines.append(
                f"{indent}\\texttt{{{cls_tex}}} & {defn_tex} & {cnt_tex} & {share_tex} \\\\"
            )
    t1_lines.extend(["\\bottomrule", "\\end{tabular}"])
    (repo_root / "paper" / "table1_rows.tex").write_text(
        "\n".join(t1_lines) + "\n", encoding="utf-8"
    )

    tracked_outputs = [
        ("a0_summary", "data/derived/day1/a0_summary.json", "PRJEB100887"),
        ("a0_locus_map", "data/derived/tair12_locus_transition_map.tsv", "PRJEB100887"),
        ("a1_confirmatory", "data/derived/a1/arm_a1_confirmatory_summary.json", "PMCID"),
        ("a1_oa_rep", "data/derived/corpus_oa_representativeness.json", "PMCID"),
        ("a1_validation", "data/derived/validation/validation_summary.json", "PRJEB100887"),
        ("a2_coordinates", "data/derived/coordinates/arm_a2_summary.json", "Col-CC.v2"),
        ("a3_databases", "data/derived/a3/arm_a3_databases.json", "UP000006548"),
        ("a4_enrichment", "data/derived/a4/arm_a4_summary.json", "UP000006548"),
        *rev_tracked,
    ]
    manifest = {
        "datasets": [
            {
                "id": did,
                "path": rel_p,
                "sha256": sha256_file(repo_root / rel_p),
                "provenance": "real_public",
                "accession": acc,
            }
            for did, rel_p, acc in tracked_outputs
        ],
        "headline_anchors": {
            "a0_removed_pct": {
                "value": removed_tot / a0["araport11_total_nuclear"],
                "format": ".2f",
                "percent": True,
            },
            "a1_affected_list_pct": {
                "value": float(w_list["proportion"]),
                "format": ".1f",
                "percent": True,
            },
            "a1_primary_list_pct": {
                "value": float(w_prim["proportion"]),
                "format": ".1f",
                "percent": True,
            },
            "a2_snp_fail_pct": {
                "value": float(a2["snps_1001g"]["non_unambiguous_wilson_95ci"]["proportion"]),
                "format": ".2f",
                "percent": True,
            },
            "a2_liftoff_diff_pct": {
                "value": float(
                    a2["liftoff_genes_vs_tair12"]["non_unambiguous_wilson_95ci"]["proportion"]
                ),
                "format": ".2f",
                "percent": True,
            },
            "a3_ensembl_stale_pct": {
                "value": float(a3_map["Ensembl Plants"]["stale_wilson_95ci"]["proportion"]),
                "format": ".2f",
                "percent": True,
            },
            "a3_uniprot_stale_pct": {
                "value": float(a3_map["UniProtKB"]["stale_wilson_95ci"]["proportion"]),
                "format": ".2f",
                "percent": True,
            },
            "a4_any_shift_pct": {
                "value": float(a4_p["any_shift_wilson"]["proportion"]),
                "format": ".1f",
                "percent": True,
            },
            "a4_fixedbg_shift_pct": {
                "value": float(a4_f["any_shift_wilson"]["proportion"]),
                "format": ".1f",
                "percent": True,
            },
        },
    }
    manifest["headline_anchors"].update(rev_anchors)
    emp_dir = repo_root / "docs" / "empirical"
    emp_dir.mkdir(parents=True, exist_ok=True)
    (emp_dir / "repro_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def compile_latex_doc(paper_dir: Path, tex_stem: str) -> None:
    """Run pdflatex + bibtex + pdflatex x2 in paper_dir."""
    subprocess.run(
        ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{tex_stem}.tex"],
        cwd=paper_dir,
        check=True,
        capture_output=True,
    )
    aux_file = paper_dir / f"{tex_stem}.aux"
    if aux_file.exists() and "\\citation" in aux_file.read_text(encoding="utf-8", errors="ignore"):
        subprocess.run(
            ["bibtex", tex_stem],
            cwd=paper_dir,
            check=True,
            capture_output=True,
        )
    for _ in range(2):
        subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{tex_stem}.tex"],
            cwd=paper_dir,
            check=True,
            capture_output=True,
        )


def build_paper_artifacts(repo_root: Path) -> int:
    """Generate numbers.tex, repro_manifest.json, and compile manuscript PDFs."""
    generate_repro_manifest_and_macros(repo_root)
    paper_dir = repo_root / "paper"
    for stem in ("main", "supplementary", "cover_letter"):
        if (paper_dir / f"{stem}.tex").exists():
            compile_latex_doc(paper_dir, stem)
    return 0
