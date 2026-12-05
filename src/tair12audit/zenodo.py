"""Local Zenodo archival bundle stager (never uploads externally without approval)."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any

from tair12audit.fetch import sha256_file
from tair12audit.plantgraph_export import DATA_RELEASE

# The package's own release label. 1.0.2 added the licence notice (LICENSES.md), 1.0.3 the
# description below and 1.0.4 the list-type coding sheet; all leave the data, and the release label
# inside the lookup index (plantgraph_export.DATA_RELEASE), at 1.0.1.
PACKAGE_RELEASE = "refdrift-tair12-1.0.4"

# (path in the repository, path in the package). A file that does not exist is skipped.
PACKAGE_FILES: tuple[tuple[str, str], ...] = (
    ("LICENSE", "LICENSE"),
    ("LICENSES.md", "LICENSES.md"),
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
    ("data/derived/legacy_absent_agis.tsv", "tables/legacy_absent_agis.tsv"),
    ("config/tair12_moved_gene_agis.tsv", "tables/tair12_moved_gene_agis.tsv"),
    ("data/derived/a1/confirmatory_lists.tsv", "tables/confirmatory_lists.tsv"),
    ("data/derived/a1/confirmatory_list_members.json", "tables/confirmatory_list_members.json"),
    ("data/derived/a1/list_type_coding_sheet_100.tsv", "tables/list_type_coding_sheet_100.tsv"),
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
    *(
        (f"dist/tair12_lookup_index/{name}", f"tair12_lookup_index/{name}")
        for name in (
            "README_DEPLOY.md",
            "tair12_agi_lookup_index.json",
            "tair12_agi_lookup_index.json.gz",
            "tair12_legacy_absent_agis.tsv",
        )
    ),
)

# Zenodo's description of the record (simple HTML). {package_release} and {data_release} are
# filled in when the package is staged.
DESCRIPTION = """<p>This dataset records, locus by locus, how the <em>Arabidopsis thaliana</em>
nuclear gene catalogue changed when the community reference moved from the Araport11 annotation
on the TAIR10 assembly (RefSeq GCF_000001735.4) to the TAIR12 annotation on the telomere-to-telomere
Col-CC.v2 assembly (GenBank GCA_978657495.1, assembly GCA_028009825.2, BioProject PRJEB100887).
It also provides chain files for converting TAIR10 coordinates to Col-CC.v2. It accompanies the
study "What the switch to TAIR12 leaves stale: identifier and coordinate drift across
<em>Arabidopsis thaliana</em> genomics" (Estaji and Mao, in preparation).</p>
<p><strong>Contents</strong></p>
<ul>
<li><strong>Locus transition table</strong> (Supplementary Data Set S1,
<code>tables/Supplementary_Data_Set_S1_Locus_Transition_Map.tsv</code>). One row for each of the
42,660 nuclear AGI identifiers found in either release: 37,899 Araport11 loci and 4,761 loci new
in TAIR12. Each row gives:
<ul>
<li>the transition class: unchanged, model changed, retired, reassigned to a repeat or rRNA,
merged, or new in TAIR12;</li>
<li>for a changed model, whether only the UTRs or isoforms changed or the coding sequence or
biotype changed;</li>
<li>the biotype and coordinates in both releases;</li>
<li>the shifts of the transcription start and end sites after liftover;</li>
<li>whether the encoded proteins are conserved;</li>
<li>the replacing or overlapping TAIR12 loci, and the opposite-strand overlaps in both
releases;</li>
<li>the Araport11 symbol and synonyms;</li>
<li>a recommended action for reusing the identifier;</li>
<li>the flag for the 70 AGIs that TAIR documents as now naming a different gene.</li>
</ul>
</li>
<li><strong>Liftover chains</strong> (<code>chains/</code>). UCSC chain files from TAIR10 to
Col-CC.v2 for the five nuclear chromosomes, built from minimap2 whole-genome alignments. They
come in four chromosome-naming conventions (1&ndash;5, Chr1&ndash;Chr5, chr1&ndash;chr5, and the
INSDC accessions), with the alignment statistics and a chromosome-alias map.</li>
<li><strong>Literature sample</strong> (Supplementary Data Set S2,
<code>tables/Supplementary_Data_Set_S2_Sampled_850_Articles.tsv</code>). The 850 open-access
<em>A. thaliana</em> articles (2010&ndash;2026) sampled for the study. Each has its PMCID, PMID,
DOI, year, journal, title, whether its supplementary files could be retrieved, and its counts of
nuclear and outdated AGI mentions. <code>tables/confirmatory_list_members.json</code> holds the
1,014 gene lists extracted from those supplementary files.
<code>tables/list_type_coding_sheet_100.tsv</code> is a random sample of 100 of the extracted
supplementary-table columns, each with the list type the automatic screen gave it and blank columns
for two independent coders. The supplementary files themselves are not included.</li>
<li><strong>Lookup index</strong> (<code>tair12_lookup_index/</code>). The transition table as a
compact JSON index keyed by AGI (also gzipped), with maps from gene symbols and aliases to AGIs.
It comes with a table of 1,011 AGIs that appear in neither Araport11 nor TAIR12, each with its
origin.</li>
<li><strong>Analysis results</strong> (<code>tables/</code>). The results behind the study's
tables and figures:
<ul>
<li>the audit of five molecular databases (NCBI RefSeq, Ensembl Plants, UniProtKB, STRING, EBI
GOA);</li>
<li>Gene Ontology enrichment;</li>
<li>variant consequences;</li>
<li>liftover validation;</li>
<li>transcript-boundary and biotype shifts;</li>
<li>the protein comparison.</li>
</ul>
<code>tables/repro_manifest.json</code> ties each number in the study to the file it comes
from.</li>
<li><strong>Analysis plan</strong> (<code>prereg/osf.md</code>). The sampling and analysis plan,
written before the confirmatory analyses.</li>
<li><strong>Checksums</strong> (<code>SHA256SUMS.txt</code>). The SHA-256 checksum of every
file.</li>
</ul>
<p><strong>Versions</strong></p>
<p>This package, {package_release}, contains data release {data_release}: its tables, chains and
lookup index are byte-identical to that release. Package refdrift-tair12-1.0.2 added the licence
files, refdrift-tair12-1.0.3 this description and a rewording of the two README files, and
{package_release} the list-type coding sheet.</p>
<p>Release refdrift-tair12-1.0.1 repaired 235 TAIR12 gene symbols that the INSDC record writes as
spreadsheet numbers, for example "ARA 1.00" for ARA1. The original text can still be searched in
the lookup index.</p>
<p><strong>Sources and code</strong></p>
<p>Every input is a public GenBank or RefSeq record, or NCBI gene_history. The one exception is
the moved-gene flag, which is derived from TAIR's <code>TAIR12_name_moved_loci.tsv</code> and the
TAIR12 FAQ; TAIR's file itself is not redistributed. The code that builds this package is refdrift
(<a href="https://github.com/ehsanestaji/refdrift">https://github.com/ehsanestaji/refdrift</a>,
tag {package_release}); the lookup index records the commit it was built from in its
<code>git_commit</code> field.</p>
<p><strong>Licences</strong></p>
<ul>
<li>The data are released under CC BY 4.0, and the code under the MIT licence.</li>
<li>The moved-gene flag is used under the
<a href="https://phoenixbioinformatics.atlassian.net/wiki/display/COM/TAIR+Terms+of+Use">TAIR Terms
of Use</a>; please also cite Reiser et al. (2026), <em>Genetics</em> 232(4):iyaf248,
doi:10.1093/genetics/iyaf248.</li>
</ul>
<p><strong>How to cite</strong></p>
<p>Please cite the study (Estaji and Mao, in preparation) and this record.</p>"""


def stage_zenodo_package(repo_root: Path) -> dict[str, Any]:
    """Assemble redistribution-safe derived artifacts and SHA256SUMS in dist/zenodo_package/."""
    pkg_dir = repo_root / "dist" / "zenodo_package"
    if pkg_dir.exists():
        shutil.rmtree(pkg_dir)
    (pkg_dir / "chains").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "tables").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "prereg").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "tair12_lookup_index").mkdir(parents=True, exist_ok=True)

    for src_rel, dst_rel in PACKAGE_FILES:
        src = repo_root / src_rel
        if src.exists():
            shutil.copy2(src, pkg_dir / dst_rel)

    metadata = {
        "title": (
            "TAIR12 Transition Audit: Sequence-Verified TAIR10-to-Col-CC.v2 Liftover Chains, "
            "Locus Transition Tables, and Reproducibility Manifests"
        ),
        "upload_type": "dataset",
        "version": PACKAGE_RELEASE,
        "description": DESCRIPTION.format(
            package_release=PACKAGE_RELEASE, data_release=DATA_RELEASE
        ),
        "license": "cc-by-4.0",
        "software_license": "MIT",
        "creators": [
            {
                "name": "Estaji, Ehsan",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-901 87 Umeå, Sweden"
                ),
                "orcid": "0009-0005-0838-228X",
            },
            {
                "name": "Mao, Jian-Feng",
                "affiliation": (
                    "Umeå Plant Science Centre, Department of Plant Physiology, "
                    "Umeå University, SE-901 87 Umeå, Sweden"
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
