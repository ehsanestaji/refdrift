"""Macros, manifest anchors, and tracked outputs for the revision analyses."""

from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Any


def _pct(val: float, digits: int = 1) -> str:
    return f"{100.0 * val:.{digits}f}"


def _int(val: float) -> str:
    return f"{int(val):,}"


def _p(val: float) -> str:
    return (
        f"{val:.2g}"
        if val >= 1e-3
        else f"{val:.1e}".replace("e-0", "e-").replace("e-", r"\times 10^{-") + "}"
    )


def _load(repo_root: Path, rel: str) -> dict[str, Any]:
    return json.loads((repo_root / rel).read_text(encoding="utf-8"))


def _moved_gene_counts(repo_root: Path) -> Counter[str]:
    with (repo_root / S1_TSV).open(encoding="utf-8") as fh:
        return Counter(
            r["tair12_moved_gene_kind"]
            for r in csv.DictReader(fh, delimiter="\t")
            if r["tair12_moved_gene_kind"]
        )


def _moved_same_sequence(repo_root: Path) -> int:
    """Relocated AGIs whose TAIR12 copy TAIR calls identical or nearly identical in sequence."""
    with (repo_root / MOVED_TSV).open(encoding="utf-8") as fh:
        return sum(
            r["kind"] == "relocated_to_other_copy"
            and r["sequence_vs_araport11"] in ("identical", "nearly identical")
            for r in csv.DictReader(fh, delimiter="\t")
        )


ROBUSTNESS = "data/derived/a1/a1_robustness.json"
CONSEQUENCE = "data/derived/coordinates/snp_consequence.json"
GO_NULL = "data/derived/a4/arm_a4_null_summary.json"
PROT_SPLITS = "data/derived/day1/proteins_and_splits.json"
VIG_ATTR = "data/derived/day1/vignettes_and_attrition.json"
MULTIOMICS = "data/derived/day1/multiomics_impacts.json"
S1_TSV = "data/derived/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv"
LEGACY_TSV = "data/derived/legacy_absent_agis.tsv"
MOVED_TSV = "config/tair12_moved_gene_agis.tsv"
PG_INDEX = "dist/tair12_lookup_index/tair12_agi_lookup_index.json"


def revision_outputs(
    repo_root: Path,
) -> tuple[dict[str, str], dict[str, Any], list[tuple[str, str, str]]]:
    """Return (LaTeX macros, headline anchors, tracked derived outputs) for revision analyses."""
    rb = _load(repo_root, ROBUSTNESS)
    cq = _load(repo_root, CONSEQUENCE)["summary"]
    go = _load(repo_root, GO_NULL)
    ps = _load(repo_root, PROT_SPLITS)
    va = _load(repo_root, VIG_ATTR)
    mo = _load(repo_root, MULTIOMICS)
    ab = mo["granular_biotypes"]["araport11_by_biotype"]
    tb = mo["granular_biotypes"]["tair12_by_biotype"]
    bs = mo["coding_boundary_shifts"]
    ao = mo["antisense_overlaps"]
    att = va["supplement_attrition"]["breakdown"]
    leg = va["legacy_unmatched_agis"]
    ss = va["strict_liftover_sensitivity"]
    vg = va["vignettes"]
    pr = ps["protein_comparison"]
    dc = ps["retired_and_split_merge_decomposition"]
    mv = _moved_gene_counts(repo_root)
    mv_same = _moved_same_sequence(repo_root)
    rc = ps["reiser2026_table2_reconciliation"]
    a2 = _load(repo_root, "data/derived/coordinates/arm_a2_summary.json")
    fails = [
        a2[k]["non_unambiguous_wilson_95ci"]["proportion"]
        for k in ("snps_1001g", "araport11_exons", "araport11_gtag_introns", "geo_beds")
    ]
    gr = rb["genome_removed_by_araport11_biotype"]
    gr_total = sum(gr.values())
    gr_noncoding = gr_total - gr.get("protein_coding", 0)

    st = rb["size_strata"]
    lm = rb["logistic_model"]
    cur = rb["deduplicated_curated_lists"]
    cw, cb = cur["wilson"], cur["cluster_bootstrap"]
    ded = rb["deduplicated_all_lists"]
    cats = rb["list_category_counts"]
    m: dict[str, str] = {
        "ATwoMinOkPct": _pct(1.0 - max(fails)),
        "ATwoMaxOkPct": _pct(1.0 - min(fails)),
        "AZeroRemovedNonCoding": _int(gr_noncoding),
        "AZeroRemovedNonCodingPct": _pct(gr_noncoding / gr_total),
        "AOneMedianSize": _int(rb["list_size_quantiles"]["median"]),
        "AOneSizeSmallAff": _int(st["10-49"]["successes"]),
        "AOneSizeSmallTot": _int(st["10-49"]["total"]),
        "AOneSizeSmallPct": _pct(st["10-49"]["proportion"]),
        "AOneSizeMidPct": _pct(st["50-199"]["proportion"]),
        "AOneSizeLargePct": _pct(st["200-999"]["proportion"]),
        "AOneSizeHugeAff": _int(st["1000-4999"]["successes"] + st[">=5000"]["successes"]),
        "AOneSizeHugeTot": _int(st["1000-4999"]["total"] + st[">=5000"]["total"]),
        "AOneSizeHugePct": _pct(
            (st["1000-4999"]["successes"] + st[">=5000"]["successes"])
            / (st["1000-4999"]["total"] + st[">=5000"]["total"])
        ),
        "AOneSizeEntryRatePct": _pct(st["50-199"]["per_entry_rate"], 2),
        "AOneSizeOR": f"{lm['log10_list_size']['odds_ratio']:.1f}",
        "AOneSizeORLow": f"{lm['log10_list_size']['or_ci_low']:.1f}",
        "AOneSizeORHigh": f"{lm['log10_list_size']['or_ci_high']:.1f}",
        "AOneYearAdjOR": f"{lm['year_minus_2010']['odds_ratio']:.3f}",
        "AOneYearAdjP": f"{lm['year_minus_2010']['lrt_p_value']:.2f}",
        "AOneCuratedAff": _int(cw["successes"]),
        "AOneCuratedTot": _int(cw["total"]),
        "AOneCuratedPct": _pct(cw["proportion"]),
        "AOneCuratedBootLow": _pct(cb["ci_low"]),
        "AOneCuratedBootHigh": _pct(cb["ci_high"]),
        "AOneCuratedPapers": _int(cur["n_papers"]),
        "AOneCuratedPaperPct": _pct(cur["per_paper"]["proportion"]),
        "AOneDedupLists": _int(ded["n_lists"]),
        "AOneDedupPct": _pct(ded["wilson"]["proportion"]),
        "AOneWeightedPct": _pct(rb["design_weighted"]["per_list"]),
        "AOneWeightedPaperPct": _pct(rb["design_weighted"]["per_paper"]),
        "AOneSingleAgiLists": _int(rb["affected_lists_with_one_affected_agi"]),
        "AOneDepletionFold": f"{rb['entry_depletion_fold']:.1f}",
        "AOneAbsentEntries": _int(rb["entries_absent_from_araport11_and_tair12"]),
        "AOneAbsentLists": _int(rb["lists_with_absent_entries"]),
        "AOneNewEntries": _int(rb["entries_new_in_tair12"]),
        "AOneNewLists": _int(rb["lists_with_new_in_tair12_entries"]),
        "AOneDescCols": _int(cats.get("description_column", 0)),
        "AOneHomologCols": _int(cats.get("cross_species_homolog", 0)),
        "AOneGenomeTables": _int(cats.get("genome_scale_table", 0)),
        # SNP consequence re-annotation
        "CqN": _int(cq["snps_annotated"]),
        "CqChangedPct": _pct(cq["class_changed"]["proportion"]),
        "CqChanged": _int(cq["class_changed"]["successes"]),
        "CqGenicChangedPct": _pct(cq["class_changed_among_genic"]["proportion"]),
        "CqPaChanged": _int(cq["protein_altering_status_changed"]["successes"]),
        "CqPaChangedPct": _pct(cq["protein_altering_status_changed"]["proportion"], 2),
        "CqPaBase": _int(cq["protein_altering_under_araport11"]),
        "CqPaLost": _int(cq["protein_altering_lost_in_tair12"]),
        "CqPaGained": _int(cq["protein_altering_gained_in_tair12"]),
        "CqGeneChangedPct": _pct(cq["overlapped_gene_set_changed"]["proportion"]),
        "CqNcBefore": _int(cq["araport11_class_counts"].get("noncoding_exon", 0)),
        "CqNcAfter": _int(cq["tair12_class_counts"].get("noncoding_exon", 0)),
        "CqQcMetPct": _pct(
            min(cq["cds_qc_araport11"]["start_met_share"], cq["cds_qc_tair12"]["start_met_share"])
        ),
        "CqTxAraport": _int(cq["cds_qc_araport11"]["coding_transcripts"]),
        "CqTxTair": _int(cq["cds_qc_tair12"]["coding_transcripts"]),
        # GO enrichment redesign
        "GoUnivAraport": _int(go["araport11_universe"]),
        "GoUnivTair": _int(go["tair12_universe"]),
        "GoAffFullPct": _pct(go["affected_full_transition"]["wilson"]["proportion"]),
        "GoCtrlFullPct": _pct(go["control_full_transition"]["wilson"]["proportion"]),
        "GoFixedPct": _pct(go["affected_fixed_universe"]["wilson"]["proportion"]),
        "GoNullPct": _pct(go["matched_null_any_shift_rate"]),
        "GoNullReps": _int(go["null_reps_per_list"]),
        "GoNullLists": _int(go["n_lists_with_null"]),
        "GoSigJObs": f"{go['fixed_sig_jaccard_median']:.3f}",
        "GoSigJNull": f"{go['null_sig_jaccard_median']:.3f}",
        "GoRhoObs": f"{go['fixed_spearman_median']:.4f}",
        "GoRhoNull": f"{go['null_spearman_median']:.4f}",
        "GoWilcoxP": _p(go["wilcoxon_observed_vs_null_sig_jaccard_p"]),
        "GoMoreDisruptive": _int(go["lists_more_disruptive_than_all_null_draws"]),
        "GoNoAnnotRemoved": _int(go["lists_removing_no_annotated_gene"]),
        "GoNearShare": _pct(go["fixed_crossings_share_with_q_0p01_to_0p05"]),
        # Protein-level comparison & split/merge decomposition
        "ProtRetainedTotal": _int(pr["retained_protein_coding_total"]),
        "ProtExactSet": _int(pr["identical_isoform_proteome"]["successes"]),
        "ProtExactSetPct": _pct(pr["identical_isoform_proteome"]["proportion"]),
        "ProtLongestSame": _int(pr["longest_orf_identical"]["successes"]),
        "ProtLongestSamePct": _pct(pr["longest_orf_identical"]["proportion"]),
        "ProtAnySame": _int(pr["at_least_one_exact_protein_preserved"]["successes"]),
        "ProtAnySamePct": _pct(pr["at_least_one_exact_protein_preserved"]["proportion"]),
        "ProtIsoformDiffOnly": _int(pr["shared_protein_isoforms_pruned_or_added"]),
        "ProtAllAltered": _int(pr["all_isoform_proteins_altered"]["successes"]),
        "ProtAllAlteredPct": _pct(pr["all_isoform_proteins_altered"]["proportion"], 2),
        "ProtDemoted": _int(pr["demoted_noncoding_or_pseudogene"]["successes"]),
        "RetSplitCandidates": _int(dc["putative_split_loci"]),
        "RetOtherGeneOverlap": _int(dc["retired_overlapping_other_tair12_genes"]),
        "RetOverlapNewOnly": _int(dc["retired_decomposition"]["overlaps_new_tair12_locus"]),
        "RetOverlapPreexisting": _int(
            dc["retired_decomposition"]["overlaps_preexisting_loci_only"]
        ),
        "RetMergeTargets": _int(dc["putative_merge_target_tair12_loci"]),
        "RetInMerges": _int(dc["retired_loci_in_putative_merges"]),
        "RetTeRetyped": _int(dc["retired_decomposition"]["retyped_to_at_te_locus"]),
        "RetUnannotated": _int(dc["retired_decomposition"]["unannotated_on_colcc"]),
        "RetUnlifted": _int(dc["retired_decomposition"]["unlifted_or_ambiguous"]),
        "ReiserPcTair": _int(rc["reiser2026_tair12_protein_coding"]),
        "InsdcPcTair": _int(rc["insdc_gca978657495_nuclear_protein_coding"]),
        "InsdcTeTair": _int(rc["insdc_tair12_nuclear_at_te_loci"]),
        "ReiserAltTair": _int(rc["reiser2026_tair12_alt_spliced_genes"]),
        "ReiserAltAraport": _int(rc["reiser2026_araport11_alt_spliced_genes"]),
        # M6-M9 attrition, legacy IDs, strict liftover, and vignettes
        "AttNoListTotal": _int(va["supplement_attrition"]["non_qualifying_downloaded_total"]),
        "AttPdfMedia": _int(att["pdf_or_media_only_no_tabular"]),
        "AttZeroAgi": _int(att["tabular_with_zero_nuclear_agis"]),
        "AttSubThresh": _int(att["tabular_with_1_to_9_nuclear_agis"]),
        "LegAbsentDistinct": _int(leg["total_absent_distinct_agis"]),
        "LegVerifiedEntries": _int(leg["verified_legacy_pre_araport11_entries"]),
        "LegVerifiedPct": _pct(leg["verified_legacy_share"]),
        "LegFromTairTen": _int(leg["entries_by_origin"]["retired_in_araport11_from_tair10"]),
        "LegPreTairTen": _int(leg["entries_by_origin"]["pre_tair10_legacy_in_databases"]),
        "LegUnmatched": _int(leg["entries_by_origin"]["unmatched_nonexistent_or_typo"]),
        "StrictIntronFail": _int(ss["strict_introns"]["successes"]),
        "StrictIntronPct": _pct(ss["strict_introns"]["proportion"], 2),
        "StrictGeoFail": _int(ss["strict_geo_peaks"]["successes"]),
        "StrictGeoPct": _pct(ss["strict_geo_peaks"]["proportion"], 2),
        "VigLostAgi": str(vg["snp_stop_lost_to_intron"]["agi"]),
        "VigLostTairTenPos": _int(vg["snp_stop_lost_to_intron"]["tair10_pos"]),
        "VigLostColPos": _int(vg["snp_stop_lost_to_intron"]["colcc_pos"]),
        "VigGainAgi": str(vg["snp_utr_to_stop_gained"]["agi"]),
        "VigGainTairTenPos": _int(vg["snp_utr_to_stop_gained"]["tair10_pos"]),
        "VigGainColPos": _int(vg["snp_utr_to_stop_gained"]["colcc_pos"]),
        # Multi-omics biotype, boundary, and antisense overlap metrics
        "MoLncTotA": _int(ab["lncRNA"]["araport11_total"]),
        "MoLncKept": _int(ab["lncRNA"]["retained_in_tair12"]),
        "MoLncRem": _int(ab["lncRNA"]["removed_in_tair12"]),
        "MoLncRemPct": _pct(ab["lncRNA"]["removed_share"]),
        "MoLncNew": _int(tb["lncRNA"]["new_in_tair12"]),
        "MoLncTotT": _int(tb["lncRNA"]["tair12_total"]),
        "MoAntiTotA": _int(ab["antisense_RNA"]["araport11_total"]),
        "MoAntiNew": _int(tb["antisense_RNA"]["new_in_tair12"]),
        "MoAntiTotT": _int(tb["antisense_RNA"]["tair12_total"]),
        "MoMirTotA": _int(ab["miRNA"]["araport11_total"]),
        "MoMirKept": _int(ab["miRNA"]["retained_in_tair12"]),
        "MoMirKeptPct": _pct(1.0 - ab["miRNA"]["removed_share"]),
        "MoMirRem": _int(ab["miRNA"]["removed_in_tair12"]),
        "MoMirNew": _int(tb["miRNA"]["new_in_tair12"]),
        "MoSnoTotA": _int(ab["snoRNA"]["araport11_total"]),
        "MoSnoRem": _int(ab["snoRNA"]["removed_in_tair12"]),
        "MoSnoRemPct": _pct(ab["snoRNA"]["removed_share"]),
        "MoSnoNew": _int(tb["snoRNA"]["new_in_tair12"]),
        "MoSnoTotT": _int(tb["snoRNA"]["tair12_total"]),
        "MoSnTotA": _int(ab["snRNA"]["araport11_total"]),
        "MoSnRem": _int(ab["snRNA"]["removed_in_tair12"]),
        "MoSnRemPct": _pct(ab["snRNA"]["removed_share"]),
        "MoSnNew": _int(tb["snRNA"]["new_in_tair12"]),
        "MoTrnaTotA": _int(ab["tRNA"]["araport11_total"]),
        "MoTrnaRem": _int(ab["tRNA"]["removed_in_tair12"]),
        "MoTrnaRemPct": _pct(ab["tRNA"]["removed_share"]),
        "MoPcTotA": _int(ab["protein_coding"]["araport11_total"]),
        "MoPcRem": _int(ab["protein_coding"]["removed_in_tair12"]),
        "MoPcRemPct": _pct(ab["protein_coding"]["removed_share"]),
        "MoPcNew": _int(tb["protein_coding"]["new_in_tair12"]),
        "MoBoundaryN": _int(bs["lifted_retained_coding_genes"]),
        "MoTssAny": _int(bs["tss_shifted_gt_0bp"]["successes"]),
        "MoTssAnyPct": _pct(bs["tss_shifted_gt_0bp"]["proportion"]),
        "MoTssFifty": _int(bs["tss_shifted_ge_50bp"]["successes"]),
        "MoTssFiftyPct": _pct(bs["tss_shifted_ge_50bp"]["proportion"]),
        "MoTssTwoH": _int(bs["tss_shifted_ge_200bp"]["successes"]),
        "MoTssTwoHPct": _pct(bs["tss_shifted_ge_200bp"]["proportion"]),
        "MoTesAny": _int(bs["tes_shifted_gt_0bp"]["successes"]),
        "MoTesAnyPct": _pct(bs["tes_shifted_gt_0bp"]["proportion"]),
        "MoTesFifty": _int(bs["tes_shifted_ge_50bp"]["successes"]),
        "MoTesFiftyPct": _pct(bs["tes_shifted_ge_50bp"]["proportion"]),
        "MoTesTwoH": _int(bs["tes_shifted_ge_200bp"]["successes"]),
        "MoTesTwoHPct": _pct(bs["tes_shifted_ge_200bp"]["proportion"]),
        "MoOppNcA": _int(ao["araport11"]["overlapped_by_opposite_strand_noncoding"]["successes"]),
        "MoOppNcAPct": _pct(
            ao["araport11"]["overlapped_by_opposite_strand_noncoding"]["proportion"]
        ),
        "MoOppNcT": _int(ao["tair12"]["overlapped_by_opposite_strand_noncoding"]["successes"]),
        "MoOppNcTPct": _pct(ao["tair12"]["overlapped_by_opposite_strand_noncoding"]["proportion"]),
        "MoOppAnyT": _int(ao["tair12"]["overlapped_by_opposite_strand_gene"]["successes"]),
        "MoOppAnyTPct": _pct(ao["tair12"]["overlapped_by_opposite_strand_gene"]["proportion"]),
        "MoDatasetLoci": _int(mo["supplemental_datasets"]["s1_total_loci"]),
        "MovedRelocatedCopy": _int(mv["relocated_to_other_copy"]),
        "MovedNeighbourSwap": _int(mv["neighbour_swap"]),
        "MovedRelocatedSameSeq": _int(mv_same),
    }
    anchors = {
        "a1_curated_list_pct": {"value": cw["proportion"], "format": ".1f", "percent": True},
        "prot_any_preserved_pct": {
            "value": pr["at_least_one_exact_protein_preserved"]["proportion"],
            "format": ".1f",
            "percent": True,
        },
        "snp_consequence_changed_pct": {
            "value": cq["class_changed"]["proportion"],
            "format": ".1f",
            "percent": True,
        },
        "go_matched_null_pct": {
            "value": go["matched_null_any_shift_rate"],
            "format": ".1f",
            "percent": True,
        },
        "legacy_verified_pct": {
            "value": leg["verified_legacy_share"],
            "format": ".1f",
            "percent": True,
        },
        "lncrna_removed_pct": {
            "value": ab["lncRNA"]["removed_share"],
            "format": ".1f",
            "percent": True,
        },
        "tss_shifted_50bp_pct": {
            "value": bs["tss_shifted_ge_50bp"]["proportion"],
            "format": ".1f",
            "percent": True,
        },
        "tes_shifted_50bp_pct": {
            "value": bs["tes_shifted_ge_50bp"]["proportion"],
            "format": ".1f",
            "percent": True,
        },
        "moved_relocated_to_other_copy_n": {
            "value": mv["relocated_to_other_copy"],
            "format": "d",
            "percent": False,
        },
        "moved_neighbour_swap_n": {
            "value": mv["neighbour_swap"],
            "format": "d",
            "percent": False,
        },
        "moved_relocated_same_sequence_n": {"value": mv_same, "format": "d", "percent": False},
    }
    tracked = [
        ("a1_robustness", ROBUSTNESS, "Europe PMC OA supplements (derived)"),
        ("proteins_and_splits", PROT_SPLITS, "GCF_000001735.4 + GCA_978657495.1"),
        ("vignettes_and_attrition", VIG_ATTR, "GCA_000001735.1 + NCBI Gene History + EPMC"),
        ("multiomics_impacts", MULTIOMICS, "GCF_000001735.4 + GCA_978657495.1 + TAIR10->Col-CC.v2"),
        ("snp_consequence", CONSEQUENCE, "1001 Genomes + GCF_000001735.4 + GCA_978657495.1"),
        ("a4_null_summary", GO_NULL, "EBI GOA 2.2 + go-basic 2026-08-08"),
        ("s1_locus_transition_map", S1_TSV, "GCF_000001735.4 + GCA_978657495.1"),
        ("legacy_absent_agis", LEGACY_TSV, "GCA_000001735.1 + NCBI Gene History + databases"),
        ("tair12_moved_gene_agis", MOVED_TSV, "TAIR12 documentation (arabidopsis.org)"),
        ("plantgraph_lookup_index", PG_INDEX, "GCA_978657495.1"),
        ("plantgraph_lookup_index_gz", PG_INDEX + ".gz", "GCA_978657495.1"),
    ]
    return m, anchors, tracked
