"""Local Zenodo archival bundle stager (never uploads externally without approval)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any

from tair12audit.fetch import sha256_file


def stage_zenodo_package(repo_root: Path) -> dict[str, Any]:
    """Assemble redistribution-safe derived artifacts and SHA256SUMS in dist/zenodo_package/."""
    pkg_dir = repo_root / "dist" / "zenodo_package"
    if pkg_dir.exists():
        shutil.rmtree(pkg_dir)
    (pkg_dir / "chains").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "tables").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "prereg").mkdir(parents=True, exist_ok=True)

    copies = [
        ("LICENSE", "LICENSE"),
        ("README.md", "README.md"),
        ("prereg/osf.md", "prereg/osf.md"),
        ("config/sources.yaml", "tables/sources.yaml"),
        ("config/geo_beds.yaml", "tables/geo_beds.yaml"),
        ("config/confirmatory_sample_850.json", "tables/confirmatory_sample_850.json"),
        ("docs/empirical/repro_manifest.json", "tables/repro_manifest.json"),
        ("data/derived/day1/a0_summary.json", "tables/a0_summary.json"),
        ("data/derived/day1/proteins_and_splits.json", "tables/proteins_and_splits.json"),
        ("data/derived/day1/vignettes_and_attrition.json", "tables/vignettes_and_attrition.json"),
        ("data/derived/day1/multiomics_impacts.json", "tables/multiomics_impacts.json"),
        ("data/derived/table1_a0_classes.tsv", "tables/table1_a0_classes.tsv"),
        (
            "data/derived/tair12_locus_transition_map.tsv",
            "tables/tair12_locus_transition_map.tsv",
        ),
        (
            "data/derived/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv",
            "tables/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv",
        ),
        (
            "data/derived/Supplementary_Data_Set_S2_Sampled_850_Articles.tsv",
            "tables/Supplementary_Data_Set_S2_Sampled_850_Articles.tsv",
        ),
        ("data/derived/a1/confirmatory_lists.tsv", "tables/confirmatory_lists.tsv"),
        ("data/derived/a1/confirmatory_list_members.json", "tables/confirmatory_list_members.json"),
        (
            "data/derived/a1/arm_a1_confirmatory_summary.json",
            "tables/arm_a1_confirmatory_summary.json",
        ),
        (
            "data/derived/corpus_oa_representativeness.json",
            "tables/corpus_oa_representativeness.json",
        ),
        ("data/derived/validation/validation_summary.json", "tables/validation_summary.json"),
        ("data/derived/coordinates/arm_a2_summary.json", "tables/arm_a2_summary.json"),
        (
            "data/derived/coordinates/spatial_failure_bins_100kb.tsv",
            "tables/spatial_failure_bins_100kb.tsv",
        ),
        ("data/derived/a3/arm_a3_databases.json", "tables/arm_a3_databases.json"),
        ("data/derived/a3/arm_a3_databases.tsv", "tables/arm_a3_databases.tsv"),
        ("data/derived/a4/arm_a4_summary.json", "tables/arm_a4_summary.json"),
        ("data/derived/a4/arm_a4_null_summary.json", "tables/arm_a4_null_summary.json"),
        ("data/derived/a1/a1_robustness.json", "tables/a1_robustness.json"),
        ("data/derived/coordinates/snp_consequence.json", "tables/snp_consequence.json"),
        ("data/derived/chains/TAIR10_to_ColCCv2.num.chain", "chains/TAIR10_to_ColCCv2.num.chain"),
        ("data/derived/chains/TAIR10_to_ColCCv2.chr.chain", "chains/TAIR10_to_ColCCv2.chr.chain"),
        (
            "data/derived/chains/TAIR10_to_ColCCv2.ucsc_chr.chain",
            "chains/TAIR10_to_ColCCv2.ucsc_chr.chain",
        ),
        (
            "data/derived/chains/TAIR10_to_ColCCv2.insdc.chain",
            "chains/TAIR10_to_ColCCv2.insdc.chain",
        ),
        ("data/derived/chains/chromosome_alias_map.json", "chains/chromosome_alias_map.json"),
        ("data/derived/chains/chain_build_stats.json", "chains/chain_build_stats.json"),
    ]

    for src_rel, dst_rel in copies:
        src = repo_root / src_rel
        if src.exists():
            shutil.copy2(src, pkg_dir / dst_rel)

    metadata = {
        "title": (
            "TAIR12 Transition Audit: Sequence-Verified TAIR10-to-Col-CC.v2 Liftover Chains, "
            "Locus Transition Tables, and Reproducibility Manifests"
        ),
        "upload_type": "dataset",
        "license": "cc-by-4.0",
        "software_license": "MIT",
        "creators": [
            {
                "name": "Estaji, Ehsan",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-90187 Umeå, Sweden"
                ),
                "orcid": "0009-0005-0838-228X",
            },
            {
                "name": "Zhao, Shi-Wei",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-90187 Umeå, Sweden"
                ),
            },
            {
                "name": "Chen, Zhao-Yang",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-90187 Umeå, Sweden"
                ),
            },
            {
                "name": "Nie, Shuai",
                "affiliation": (
                    "Rice Research Institute, Guangdong Academy of Agricultural Sciences & "
                    "Key Laboratory of Genetics and Breeding of High Quality Rice in Southern "
                    "China (Co-construction by Ministry and Province), Ministry of Agriculture "
                    "and Rural Affairs & Guangdong Key Laboratory of New Technology in Rice "
                    "Breeding, Guangzhou 510640, China"
                ),
            },
            {
                "name": "Mao, Jian-Feng",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-90187 Umeå, Sweden"
                ),
                "orcid": "0000-0001-9735-8516",
            },
        ],
        "keywords": [
            "Arabidopsis thaliana",
            "TAIR12",
            "Araport11",
            "TAIR10",
            "Col-CC.v2",
            "liftover chain",
            "identifier drift",
        ],
    }
    (pkg_dir / "ZENODO_METADATA.json").write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    checksum_lines = []
    files_staged = sorted(
        p for p in pkg_dir.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt"
    )
    for fpath in files_staged:
        rel = fpath.relative_to(pkg_dir)
        checksum_lines.append(f"{sha256_file(fpath)}  {rel}")
    (pkg_dir / "SHA256SUMS.txt").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    return {"package_dir": str(pkg_dir), "file_count": len(files_staged)}
