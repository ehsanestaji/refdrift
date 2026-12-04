"""Full confirmatory orchestrator (`make all`, `make figures`, Arm A1 + A3 + A4)."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

import yaml

from tair12audit.corpus_confirmatory import (
    run_confirmatory_sample_extraction,
    select_confirmatory_850,
)
from tair12audit.databases import run_databases_audit
from tair12audit.enrich import (
    run_enrichment_consequence_audit,
    sample_100_affected_lists,
    sample_100_unaffected_lists,
)
from tair12audit.fetch import PoliteFetcher
from tair12audit.figures import plot_figure1_alluvial, plot_figure2_gene_lists
from tair12audit.figures_coord import plot_figure3_coordinates
from tair12audit.figures_db import plot_figure4_databases
from tair12audit.history import A0Map
from tair12audit.resolve import (
    export_locus_transition_map_tsv,
    resolve_gene_list,
    summarize_resolved_lists,
)
from tair12audit.validate import (
    save_validation_summary,
    validate_20_parsed_lists,
    validate_50_random_agis,
)


def run_confirmatory_a1(
    repo_root: Path,
    a0_map: A0Map,
    provenance_log: Path,
    seed: int = 20261204,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Execute confirmatory 850-article Europe PMC Arm A1 audit and render Figure 2."""
    pilot_file = repo_root / "data" / "derived" / "day1" / "pilot_pmcids.txt"
    pilot_pmcids = (
        set(pilot_file.read_text(encoding="utf-8").split()) if pilot_file.exists() else set()
    )

    total_hits, eligible_total, sampled_850, h4_reserve = select_confirmatory_850(
        repo_root=repo_root,
        provenance_log=provenance_log,
        pilot_pmcids=pilot_pmcids,
        per_year=50,
        years=(2010, 2026),
        seed=seed,
    )
    denom, paper_lists, attempted_log = run_confirmatory_sample_extraction(
        papers=sampled_850,
        total_hits=total_hits,
        eligible_total=eligible_total,
        raw_dir=repo_root / "data" / "raw",
        provenance_log=provenance_log,
        min_nuclear_agis=10,
        max_workers=12,
    )

    resolved = [resolve_gene_list(pl, a0_map) for pl in paper_lists]
    stats_summary = summarize_resolved_lists(resolved, seed=seed, n_boot=n_boot)

    a1_dir = repo_root / "data" / "derived" / "a1"
    a1_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "random_seed": seed,
        "excluded_pilot_pmcids": len(pilot_pmcids),
        "corpus_denominators": asdict(denom),
        "killtest_statistics": stats_summary,
        "confirmatory_statistics": stats_summary,
        "attempted_papers": attempted_log,
    }
    (a1_dir / "arm_a1_confirmatory_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n",
        encoding="utf-8",
    )

    tsv_path = a1_dir / "confirmatory_lists.tsv"
    if resolved:
        fields = [k for k in asdict(resolved[0]) if k != "affected_loci"] + ["affected_loci"]
        with tsv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for r in resolved:
                row = asdict(r)
                row["affected_loci"] = ",".join(r.affected_loci)
                writer.writerow(row)

    list_members: list[dict[str, Any]] = []
    for pl, res in zip(paper_lists, resolved, strict=True):
        list_members.append(
            {
                "paper_id": res.paper_id,
                "pmcid": res.pmcid,
                "pub_year": res.pub_year,
                "source_file": res.source_file,
                "sheet_or_table": res.sheet_or_table,
                "column_index": res.column_index,
                "column_header": res.column_header,
                "is_primary_id_column": res.is_primary_id_column,
                "is_affected": res.is_affected,
                "n_nuclear_agis": res.n_nuclear,
                "nuclear_agis": list(pl.extracted.nuclear_loci),
            }
        )

    # Pre-registered H4 supplement: if <100 affected <=500-gene primary-ID lists in 850,
    # draw additional affected lists from h4_reserve solely for H4 without altering H1.
    prim_aff_count = sum(
        1
        for m in list_members
        if m["is_primary_id_column"] and m["is_affected"] and 10 <= m["n_nuclear_agis"] <= 500
    )
    if prim_aff_count < 100 and h4_reserve:
        _, res_pl, _ = run_confirmatory_sample_extraction(
            papers=h4_reserve,
            total_hits=total_hits,
            eligible_total=eligible_total,
            raw_dir=repo_root / "data" / "raw",
            provenance_log=provenance_log,
            min_nuclear_agis=10,
            max_workers=4,
        )
        for pl in res_pl:
            r = resolve_gene_list(pl, a0_map)
            if r.is_primary_id_column and r.is_affected and 10 <= r.n_nuclear <= 500:
                list_members.append(
                    {
                        "paper_id": r.paper_id,
                        "pmcid": r.pmcid,
                        "pub_year": r.pub_year,
                        "source_file": r.source_file,
                        "sheet_or_table": r.sheet_or_table,
                        "column_index": r.column_index,
                        "column_header": r.column_header,
                        "is_primary_id_column": r.is_primary_id_column,
                        "is_affected": r.is_affected,
                        "n_nuclear_agis": r.n_nuclear,
                        "nuclear_agis": list(pl.extracted.nuclear_loci),
                        "h4_supplement": True,
                    }
                )

    (a1_dir / "confirmatory_list_members.json").write_text(
        json.dumps(list_members) + "\n",
        encoding="utf-8",
    )
    plot_figure2_gene_lists(
        payload,
        repo_root / "paper" / "figures" / "fig2_gene_lists",
        pilot_label=False,
    )
    return payload


def run_arm_a4(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
    fetcher: PoliteFetcher,
    seed: int = 20261204,
) -> dict[str, Any]:
    """Download/verify GO ontology + GAF and execute Arm A4 on 100 sampled affected lists."""
    src_map = sources_cfg["sources"]
    for k in ("go_basic_obo", "ebi_goa_arabidopsis", "uniprot_up000006548_idmapping"):
        entry = src_map[k]
        fetcher.download(
            source_id=k,
            url=entry["url"],
            dest=repo_root / entry["local_path"],
            license_or_terms=entry["license"],
            expected_sha256=entry.get("expected_sha256"),
            notes=entry.get("release", ""),
        )

    members_path = repo_root / "data" / "derived" / "a1" / "confirmatory_list_members.json"
    members = json.loads(members_path.read_text(encoding="utf-8"))
    sampled_100 = sample_100_affected_lists(members, target_n=100, max_genes=500, seed=seed)
    ctrl_100 = sample_100_unaffected_lists(members, target_n=100, max_genes=500, seed=seed)
    return run_enrichment_consequence_audit(
        sampled_lists=sampled_100,
        obo_path=repo_root / src_map["go_basic_obo"]["local_path"],
        gaf_gz=repo_root / src_map["ebi_goa_arabidopsis"]["local_path"],
        uniprot_idmapping_gz=repo_root / src_map["uniprot_up000006548_idmapping"]["local_path"],
        a0_map=a0_map,
        out_dir=repo_root / "data" / "derived" / "a4",
        seed=seed,
        unaffected_control_lists=ctrl_100,
        repo_root=repo_root,
    )


def regenerate_all_figures(repo_root: Path, a0_map: A0Map) -> None:
    """Regenerate Figures 1-4 from derived JSON/TSV artifacts."""
    fig_dir = repo_root / "paper" / "figures"
    plot_figure1_alluvial(a0_map.alluvial_flows(), fig_dir / "fig1_a0_alluvial")

    a1_json = repo_root / "data" / "derived" / "a1" / "arm_a1_confirmatory_summary.json"
    rob_json = repo_root / "data" / "derived" / "a1" / "a1_robustness.json"
    if a1_json.exists():
        a1_data = json.loads(a1_json.read_text(encoding="utf-8"))
        rob = json.loads(rob_json.read_text(encoding="utf-8")) if rob_json.exists() else None
        plot_figure2_gene_lists(
            a1_data, fig_dir / "fig2_gene_lists", pilot_label=False, robustness=rob
        )

    a2_json = repo_root / "data" / "derived" / "coordinates" / "arm_a2_summary.json"
    a2_tsv = repo_root / "data" / "derived" / "coordinates" / "spatial_failure_bins_100kb.tsv"
    if a2_json.exists() and a2_tsv.exists():
        a2_data = json.loads(a2_json.read_text(encoding="utf-8"))
        cq_json = repo_root / "data" / "derived" / "coordinates" / "snp_consequence.json"
        cq = json.loads(cq_json.read_text(encoding="utf-8")) if cq_json.exists() else None
        plot_figure3_coordinates(a2_data, a2_tsv, fig_dir / "fig3_coordinates", consequence=cq)

    a3_json = repo_root / "data" / "derived" / "a3" / "arm_a3_databases.json"
    if a3_json.exists():
        a3_data = json.loads(a3_json.read_text(encoding="utf-8"))
        plot_figure4_databases(a3_data, fig_dir / "fig4_databases")


def run_full_pipeline(repo_root: Path) -> int:
    """Rebuild every arm (A0, Day1/Validations, A1, A2, A3, A4) and all figures."""
    from tair12audit.cli import _load_a0, run_coordinates, run_prep_stop2

    sources_cfg = yaml.safe_load(
        (repo_root / "config" / "sources.yaml").read_text(encoding="utf-8")
    )
    provenance_log = repo_root / "logs" / "provenance.jsonl"
    fetcher = PoliteFetcher(
        provenance_log=provenance_log,
        user_agent=sources_cfg["user_agent"],
        min_interval_seconds=0.5,
        timeout_seconds=180.0,
    )
    a0_map = _load_a0(repo_root, sources_cfg, fetcher)

    run_prep_stop2(repo_root)
    export_locus_transition_map_tsv(
        a0_map, repo_root / "data" / "derived" / "tair12_locus_transition_map.tsv"
    )
    run_coordinates(repo_root)
    a1_res = run_confirmatory_a1(repo_root, a0_map, provenance_log, seed=20261204)

    src_map = sources_cfg["sources"]
    val_dir = repo_root / "data" / "derived" / "validation"
    conf_tsv = repo_root / "data" / "derived" / "a1" / "confirmatory_lists.tsv"
    agi_val = validate_50_random_agis(
        lists_tsv=conf_tsv,
        a0_map=a0_map,
        araport11_feature_table=repo_root / src_map["ncbi_araport11_feature_table"]["local_path"],
        tair12_feature_table=repo_root / src_map["ncbi_tair12_feature_table"]["local_path"],
        out_tsv=val_dir / "handcheck_50_agis.tsv",
        n_sample=50,
        seed=20261204,
    )
    list_val = validate_20_parsed_lists(
        lists_tsv=conf_tsv,
        raw_supplements_dir=repo_root / "data" / "raw" / "epmc" / "supplements",
        out_tsv=val_dir / "handcheck_20_lists.tsv",
        n_sample=20,
        seed=20261204,
    )
    save_validation_summary(
        {"agi_validation_50": agi_val, "list_validation_20": list_val},
        val_dir / "validation_summary.json",
    )

    a3_res = run_databases_audit(repo_root, sources_cfg, a0_map, fetcher)
    plot_figure4_databases(a3_res, repo_root / "paper" / "figures" / "fig4_databases")
    a4_res = run_arm_a4(repo_root, sources_cfg, a0_map, fetcher, seed=20261204)

    from tair12audit.a1_robustness import run_a1_robustness
    from tair12audit.consequence import run_snp_consequence_audit
    from tair12audit.enrich_null import run_enrichment_null_audit
    from tair12audit.multiomics import run_multiomics_and_datasets, tair12_insdc_symbol_repairs
    from tair12audit.plantgraph_export import current_git_commit, export_lookup_index
    from tair12audit.proteins_splits import run_proteins_and_splits_audit
    from tair12audit.vignettes_attrition import (
        run_vignettes_and_attrition,
        write_legacy_absent_agi_table,
    )

    run_a1_robustness(repo_root, a0_map)
    run_snp_consequence_audit(repo_root, sources_cfg)
    run_proteins_and_splits_audit(repo_root, sources_cfg, a0_map)
    run_vignettes_and_attrition(repo_root, sources_cfg, a0_map, fetcher)
    run_multiomics_and_datasets(repo_root)
    export_lookup_index(
        repo_root / "data/derived/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv",
        repo_root / "dist/tair12_lookup_index",
        legacy_tsv=write_legacy_absent_agi_table(repo_root, sources_cfg, a0_map),
        git_commit=current_git_commit(repo_root),
        insdc_symbols=tair12_insdc_symbol_repairs(repo_root),
    )
    run_enrichment_null_audit(repo_root, sources_cfg, a0_map)
    regenerate_all_figures(repo_root, a0_map)

    print(
        json.dumps(
            {
                "a1_all_lists": a1_res["confirmatory_statistics"]["per_list_affected_wilson"],
                "a1_primary_id": a1_res["confirmatory_statistics"][
                    "per_primary_id_list_affected_wilson"
                ],
                "a3_resources": len(a3_res),
                "a4_primary": a4_res["primary_rule"]["any_shift_wilson"],
            },
            indent=2,
        )
    )
    return 0
