"""Arm A2 orchestration: chains, sequence-checked liftover, Liftoff, and Figure 3."""

from __future__ import annotations

import json
from pathlib import Path

import yaml

from tair12audit.fetch import PoliteFetcher


def run_coordinates(repo_root: Path) -> int:
    """Execute Arm A2: build/verify chains, lift SNPs/exons/introns/GEO BEDs, and plot Fig 3."""
    import numpy as np

    from tair12audit.chain import build_tair10_to_colcc_chains, normalize_nuclear_chrom
    from tair12audit.coordinates import (
        audit_1001g_snps,
        audit_araport11_exons_introns,
        audit_geo_bed_files,
        write_spatial_bins_tsv,
    )
    from tair12audit.figures_coord import plot_figure3_coordinates
    from tair12audit.geo import ensure_sampled_geo_beds
    from tair12audit.liftcheck import ChainIndex, load_fasta
    from tair12audit.liftoff_eval import find_liftoff_binary, run_liftoff_audit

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
    src_map = sources_cfg["sources"]
    for key in (
        "ncbi_tair10_fna",
        "ncbi_tair12_fna",
        "ncbi_araport11_tair10_gff3",
        "ncbi_tair12_gff3",
        "ensembl_1001g_tair10_vcf",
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

    geo_manifest = ensure_sampled_geo_beds(repo_root, fetcher, target_count=25, seed=20261204)
    t10_fna = repo_root / src_map["ncbi_tair10_fna"]["local_path"]
    col_fna = repo_root / src_map["ncbi_tair12_fna"]["local_path"]
    a11_gff = repo_root / src_map["ncbi_araport11_tair10_gff3"]["local_path"]
    t12_gff = repo_root / src_map["ncbi_tair12_gff3"]["local_path"]
    vcf_path = repo_root / src_map["ensembl_1001g_tair10_vcf"]["local_path"]

    chain_dir = repo_root / "data" / "derived" / "chains"
    if not (chain_dir / "chain_build_stats.json").exists():
        chain_stats = build_tair10_to_colcc_chains(t10_fna, col_fna, chain_dir)
    else:
        chain_stats = json.loads((chain_dir / "chain_build_stats.json").read_text(encoding="utf-8"))

    idx = ChainIndex(chain_dir / "TAIR10_to_ColCCv2.num.chain")
    t10_nuc = {
        c: seq
        for k, seq in load_fasta(t10_fna).items()
        if (c := normalize_nuclear_chrom(k)) is not None
    }
    col_nuc = {
        c: seq
        for k, seq in load_fasta(col_fna).items()
        if (c := normalize_nuclear_chrom(k)) is not None
    }

    bin_size = 100_000
    fail_bins = {
        ch: np.zeros((len(s) // bin_size) + 1, dtype=np.int64) for ch, s in t10_nuc.items()
    }
    tot_bins = {ch: np.zeros((len(s) // bin_size) + 1, dtype=np.int64) for ch, s in t10_nuc.items()}

    snp_res = audit_1001g_snps(
        vcf_path=vcf_path,
        idx=idx,
        tair10_nuc=t10_nuc,
        colcc_nuc=col_nuc,
        fail_bins=fail_bins,
        tot_bins=tot_bins,
        per_chrom_sample=20_000,
        seed=20261204,
    )
    a11_res = audit_araport11_exons_introns(
        araport11_gff=a11_gff,
        tair12_gff=t12_gff,
        idx=idx,
        tair10_nuc=t10_nuc,
        colcc_nuc=col_nuc,
        fail_bins=fail_bins,
        tot_bins=tot_bins,
    )
    geo_res = audit_geo_bed_files(
        sampled_manifest=geo_manifest,
        idx=idx,
        tair10_nuc=t10_nuc,
        colcc_nuc=col_nuc,
        fail_bins=fail_bins,
        tot_bins=tot_bins,
        seed=20261204,
        repo_root=repo_root,
    )

    liftoff_res = None
    if find_liftoff_binary(repo_root) is not None:
        liftoff_res = run_liftoff_audit(
            repo_root=repo_root,
            tair10_fna=t10_fna,
            colcc_fna=col_fna,
            araport11_gff=a11_gff,
            tair12_gff=t12_gff,
            work_dir=repo_root / "data" / "derived" / "liftoff",
            threads=8,
        )

    coord_dir = repo_root / "data" / "derived" / "coordinates"
    coord_dir.mkdir(parents=True, exist_ok=True)
    spatial_tsv = coord_dir / "spatial_failure_bins_100kb.tsv"
    write_spatial_bins_tsv(fail_bins, tot_bins, spatial_tsv, bin_size=bin_size)

    summary = {
        "chain_build": chain_stats,
        "snps_1001g": snp_res,
        "araport11_exons": a11_res["araport11_exons"],
        "araport11_gtag_introns": a11_res["araport11_gtag_introns"],
        "retained_cds_models_vs_tair12": a11_res["retained_cds_models_vs_tair12"],
        "liftoff_genes_vs_tair12": liftoff_res,
        "geo_beds": geo_res,
    }
    (coord_dir / "arm_a2_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n",
        encoding="utf-8",
    )
    plot_figure3_coordinates(
        summary,
        spatial_tsv,
        repo_root / "paper" / "figures" / "fig3_coordinates",
    )
    out_msg = {
        "snps": snp_res["non_unambiguous_wilson_95ci"],
        "exons": a11_res["araport11_exons"]["non_unambiguous_wilson_95ci"],
        "introns": a11_res["araport11_gtag_introns"]["non_unambiguous_wilson_95ci"],
        "geo_beds": geo_res["non_unambiguous_wilson_95ci"],
        "cds_models": a11_res["retained_cds_models_vs_tair12"]["non_unambiguous_wilson_95ci"],
    }
    if liftoff_res is not None:
        out_msg["liftoff_models"] = liftoff_res["non_unambiguous_wilson_95ci"]
    print(json.dumps(out_msg, indent=2))
    return 0
