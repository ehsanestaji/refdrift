"""Command-line entrypoint for TAIR12 transition audit."""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path

import yaml

from tair12audit.arm_a2 import run_coordinates
from tair12audit.corpus import audit_open_access_representativeness, sample_killtest_lists
from tair12audit.fetch import PoliteFetcher
from tair12audit.figures import plot_figure1_alluvial, plot_figure2_gene_lists
from tair12audit.history import A0Map, build_a0_map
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


def _load_a0(repo_root: Path, sources_cfg: dict, fetcher: PoliteFetcher) -> A0Map:
    src_map = sources_cfg["sources"]
    for key in (
        "ncbi_tair12_gff3",
        "ncbi_araport11_tair10_gff3",
        "ncbi_tair12_fna",
        "ncbi_tair10_fna",
    ):
        entry = src_map[key]
        fetcher.download(
            source_id=key,
            url=entry["url"],
            dest=repo_root / entry["local_path"],
            license_or_terms=entry["license"],
            expected_sha256=entry.get("expected_sha256"),
            notes=entry.get("release", ""),
        )
    locushistory_opt = repo_root / src_map["tair12_direct_locushistory_optional"]["local_path"]
    return build_a0_map(
        araport11_gff=repo_root / src_map["ncbi_araport11_tair10_gff3"]["local_path"],
        tair12_gff=repo_root / src_map["ncbi_tair12_gff3"]["local_path"],
        locushistory_path=locushistory_opt if locushistory_opt.exists() else None,
        araport11_fna=repo_root / src_map["ncbi_tair10_fna"]["local_path"],
        tair12_fna=repo_root / src_map["ncbi_tair12_fna"]["local_path"],
    )


def run_day1(repo_root: Path, _preloaded_a0: A0Map | None = None) -> int:
    """Execute Day 1 annotation verification, A0 counts, and kill test."""
    sources_cfg = yaml.safe_load(
        (repo_root / "config" / "sources.yaml").read_text(encoding="utf-8")
    )
    prereg_cfg = yaml.safe_load((repo_root / "config" / "prereg.yaml").read_text(encoding="utf-8"))
    provenance_log = repo_root / "logs" / "provenance.jsonl"
    fetcher = PoliteFetcher(
        provenance_log=provenance_log,
        user_agent=sources_cfg["user_agent"],
        min_interval_seconds=0.8,
        timeout_seconds=180.0,
    )

    a0_map = _preloaded_a0 or _load_a0(repo_root, sources_cfg, fetcher)
    day1_dir = repo_root / "data" / "derived" / "day1"
    day1_dir.mkdir(parents=True, exist_ok=True)
    a0_summary = a0_map.summary_counts()
    (day1_dir / "a0_summary.json").write_text(
        json.dumps(a0_summary, indent=2) + "\n",
        encoding="utf-8",
    )
    a0_map.write_table1_tsv(repo_root / "data" / "derived" / "table1_a0_classes.tsv")
    export_locus_transition_map_tsv(
        a0_map, repo_root / "data" / "derived" / "tair12_locus_transition_map.tsv"
    )

    seed = int(prereg_cfg["random_seed"])
    n_boot = int(prereg_cfg["bootstrap_resamples"])
    min_agis = int(prereg_cfg["list_unit"]["min_distinct_nuclear_agis"])
    kt_cfg = prereg_cfg["kill_test"]
    years = (int(kt_cfg["corpus_years"][0]), int(kt_cfg["corpus_years"][1]))

    denom, paper_lists, attempted_log = sample_killtest_lists(
        raw_dir=repo_root / "data" / "raw",
        provenance_log=provenance_log,
        years=years,
        target_min_lists=35,
        target_max_lists=int(kt_cfg["max_lists"]),
        min_distinct_papers=8,
        min_nuclear_agis=min_agis,
        seed=seed,
    )

    pilot_pmcids = sorted({str(p["pmcid"]) for p in attempted_log if p.get("pmcid")})
    (day1_dir / "pilot_pmcids.txt").write_text("\n".join(pilot_pmcids) + "\n", encoding="utf-8")

    resolved = [resolve_gene_list(pl, a0_map) for pl in paper_lists]
    stats_summary = summarize_resolved_lists(resolved, seed=seed, n_boot=n_boot)

    threshold = float(kt_cfg["go_threshold_affected_list_share"])
    observed_rate = float(stats_summary["per_list_affected_wilson"]["proportion"])
    recommendation = "GO" if observed_rate >= threshold else "RESHAPE"

    report_payload = {
        "preregistered_threshold": threshold,
        "random_seed": seed,
        "a0_summary": a0_summary,
        "corpus_denominators": asdict(denom),
        "killtest_statistics": stats_summary,
        "observed_affected_list_rate": observed_rate,
        "recommended_decision": recommendation,
        "attempted_papers": attempted_log,
    }
    (day1_dir / "killtest_summary.json").write_text(
        json.dumps(report_payload, indent=2) + "\n",
        encoding="utf-8",
    )

    tsv_path = day1_dir / "killtest_lists.tsv"
    if resolved:
        fields = [k for k in asdict(resolved[0]) if k != "affected_loci"] + ["affected_loci"]
        with tsv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for r in resolved:
                row = asdict(r)
                row["affected_loci"] = ",".join(r.affected_loci)
                writer.writerow(row)

    print(
        json.dumps(
            {
                "a0": a0_summary,
                "killtest": stats_summary["per_list_affected_wilson"],
                "primary_id_only": stats_summary["per_primary_id_list_affected_wilson"],
                "decision": recommendation,
            },
            indent=2,
        )
    )
    return 0


def run_prep_stop2(repo_root: Path) -> int:
    """Run pre-OSF prep: OA representativeness, 50-AGI & 20-list checks, Fig 1 & pilot Fig 2."""
    sources_cfg = yaml.safe_load(
        (repo_root / "config" / "sources.yaml").read_text(encoding="utf-8")
    )
    prereg_cfg = yaml.safe_load((repo_root / "config" / "prereg.yaml").read_text(encoding="utf-8"))
    provenance_log = repo_root / "logs" / "provenance.jsonl"
    fetcher = PoliteFetcher(
        provenance_log=provenance_log,
        user_agent=sources_cfg["user_agent"],
        min_interval_seconds=0.5,
        timeout_seconds=120.0,
    )
    src_map = sources_cfg["sources"]
    for key in ("ncbi_tair12_feature_table", "ncbi_araport11_feature_table"):
        entry = src_map[key]
        fetcher.download(
            source_id=key,
            url=entry["url"],
            dest=repo_root / entry["local_path"],
            license_or_terms=entry["license"],
            expected_sha256=entry.get("expected_sha256"),
            notes=entry.get("release", ""),
        )

    a0_map = _load_a0(repo_root, sources_cfg, fetcher)
    run_day1(repo_root, _preloaded_a0=a0_map)
    fig_dir = repo_root / "paper" / "figures"
    plot_figure1_alluvial(a0_map.alluvial_flows(), fig_dir / "fig1_a0_alluvial")

    day1_dir = repo_root / "data" / "derived" / "day1"
    kt_report = json.loads((day1_dir / "killtest_summary.json").read_text(encoding="utf-8"))
    plot_figure2_gene_lists(kt_report, day1_dir / "fig2_pilot_draft", pilot_label=True)

    oa_rep = audit_open_access_representativeness(
        cache_dir=repo_root / "data" / "raw" / "epmc" / "representativeness",
        provenance_log=provenance_log,
    )
    (repo_root / "data" / "derived" / "corpus_oa_representativeness.json").write_text(
        json.dumps(oa_rep, indent=2) + "\n",
        encoding="utf-8",
    )

    val_dir = repo_root / "data" / "derived" / "validation"
    seed = int(prereg_cfg["random_seed"])
    agi_val = validate_50_random_agis(
        lists_tsv=day1_dir / "killtest_lists.tsv",
        a0_map=a0_map,
        araport11_feature_table=repo_root / src_map["ncbi_araport11_feature_table"]["local_path"],
        tair12_feature_table=repo_root / src_map["ncbi_tair12_feature_table"]["local_path"],
        out_tsv=val_dir / "handcheck_50_agis.tsv",
        n_sample=50,
        seed=seed,
    )
    list_val = validate_20_parsed_lists(
        lists_tsv=day1_dir / "killtest_lists.tsv",
        raw_supplements_dir=repo_root / "data" / "raw" / "epmc" / "supplements",
        out_tsv=val_dir / "handcheck_20_lists.tsv",
        n_sample=20,
        seed=seed,
    )
    val_summary = {"agi_validation_50": agi_val, "list_validation_20": list_val}
    save_validation_summary(val_summary, val_dir / "validation_summary.json")
    print(
        json.dumps(
            {"oa_share": oa_rep["overall_open_access_share"], "validation": val_summary}, indent=2
        )
    )
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(prog="tair12audit")
    parser.add_argument(
        "command",
        choices=[
            "day1",
            "prep-stop2",
            "coordinates",
            "confirmatory-a1",
            "databases",
            "enrich",
            "check",
            "zenodo",
            "all",
            "figures",
            "paper",
            "robustness",
            "enrich-null",
            "consequence",
            "proteins-splits",
            "vignettes-attrition",
            "multiomics",
        ],
    )
    parser.add_argument("input_path", nargs="?", type=Path, default=None)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    args = parser.parse_args()
    root = args.repo_root.resolve()

    if args.command == "day1":
        raise SystemExit(run_day1(root))
    if args.command == "prep-stop2":
        raise SystemExit(run_prep_stop2(root))
    if args.command == "coordinates":
        raise SystemExit(run_coordinates(root))

    from tair12audit.checker import run_check_command
    from tair12audit.databases import run_databases_audit
    from tair12audit.figures_db import plot_figure4_databases
    from tair12audit.pipeline import (
        regenerate_all_figures,
        run_arm_a4,
        run_confirmatory_a1,
        run_full_pipeline,
    )

    if args.command == "all":
        raise SystemExit(run_full_pipeline(root))

    sources_cfg = yaml.safe_load((root / "config" / "sources.yaml").read_text(encoding="utf-8"))
    provenance_log = root / "logs" / "provenance.jsonl"
    fetcher = PoliteFetcher(
        provenance_log=provenance_log,
        user_agent=sources_cfg["user_agent"],
        min_interval_seconds=0.5,
        timeout_seconds=180.0,
    )

    if args.command == "check":
        if args.input_path is None:
            parser.error("'check' requires an input_path (gene list or .bed file)")
        in_p = args.input_path.resolve()
        is_bed = in_p.name.lower().endswith((".bed", ".bed.gz", ".narrowpeak", ".narrowpeak.gz"))
        chain_file = root / "data" / "derived" / "chains" / "TAIR10_to_ColCCv2.num.chain"
        if is_bed:
            if not chain_file.exists():
                from tair12audit.chain import build_tair10_to_colcc_chains

                src_map = sources_cfg["sources"]
                for k in ("ncbi_tair10_fna", "ncbi_tair12_fna"):
                    e = src_map[k]
                    fetcher.download(
                        k, e["url"], root / e["local_path"], e["license"], e.get("expected_sha256")
                    )
                build_tair10_to_colcc_chains(
                    root / src_map["ncbi_tair10_fna"]["local_path"],
                    root / src_map["ncbi_tair12_fna"]["local_path"],
                    chain_file.parent,
                )
            from tair12audit.checker import check_bed_file

            rep = check_bed_file(in_p, chain_file)
            if args.output is not None:
                args.output.parent.mkdir(parents=True, exist_ok=True)
                args.output.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")
            print(json.dumps(rep, indent=2))
            raise SystemExit(0)
        a0_map = _load_a0(root, sources_cfg, fetcher)
        rep = run_check_command(in_p, a0_map, chain_file, args.output)
        print(json.dumps(rep, indent=2))
        raise SystemExit(0)

    a0_map = _load_a0(root, sources_cfg, fetcher)

    if args.command == "confirmatory-a1":
        run_confirmatory_a1(root, a0_map, provenance_log, seed=20261204)
        raise SystemExit(0)
    if args.command == "databases":
        res = run_databases_audit(root, sources_cfg, a0_map, fetcher)
        plot_figure4_databases(res, root / "paper" / "figures" / "fig4_databases")
        raise SystemExit(0)
    if args.command == "enrich":
        out = run_arm_a4(root, sources_cfg, a0_map, fetcher, seed=20261204)
        print(json.dumps(out["primary_rule"], indent=2))
        raise SystemExit(0)
    if args.command == "figures":
        regenerate_all_figures(root, a0_map)
        raise SystemExit(0)
    if args.command == "zenodo":
        from tair12audit.zenodo import stage_zenodo_package

        print(json.dumps(stage_zenodo_package(root), indent=2))
        raise SystemExit(0)
    if args.command == "robustness":
        from tair12audit.a1_robustness import run_a1_robustness

        print(json.dumps(run_a1_robustness(root, a0_map)["curated_primary_lists"], indent=2))
        raise SystemExit(0)
    if args.command == "enrich-null":
        from tair12audit.enrich_null import run_enrichment_null_audit

        print(json.dumps(run_enrichment_null_audit(root, sources_cfg, a0_map)["summary"], indent=2))
        raise SystemExit(0)
    if args.command == "consequence":
        from tair12audit.consequence import run_snp_consequence_audit

        print(json.dumps(run_snp_consequence_audit(root, sources_cfg)["summary"], indent=2))
        raise SystemExit(0)
    if args.command == "proteins-splits":
        from tair12audit.proteins_splits import run_proteins_and_splits_audit

        print(json.dumps(run_proteins_and_splits_audit(root, sources_cfg, a0_map), indent=2))
        raise SystemExit(0)
    if args.command == "vignettes-attrition":
        from tair12audit.vignettes_attrition import run_vignettes_and_attrition

        print(
            json.dumps(
                run_vignettes_and_attrition(root, sources_cfg, a0_map, fetcher),
                indent=2,
            )
        )
        raise SystemExit(0)
    if args.command == "multiomics":
        from tair12audit.multiomics import (
            run_multiomics_and_datasets,
            tair12_insdc_symbol_repairs,
        )
        from tair12audit.plantgraph_export import current_git_commit, export_lookup_index
        from tair12audit.vignettes_attrition import write_legacy_absent_agi_table

        res = run_multiomics_and_datasets(root)
        export_lookup_index(
            root / "data/derived/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv",
            root / "dist/tair12_lookup_index",
            legacy_tsv=write_legacy_absent_agi_table(root, sources_cfg, a0_map),
            git_commit=current_git_commit(root),
            insdc_symbols=tair12_insdc_symbol_repairs(root),
        )
        print(json.dumps(res["supplemental_datasets"], indent=2))
        raise SystemExit(0)
    if args.command == "paper":
        from tair12audit.manuscript import build_paper_artifacts

        raise SystemExit(build_paper_artifacts(root))


if __name__ == "__main__":
    main()
