# TAIR12 Transition Audit (`tair12audit`)

Reproducible measurement of identifier and coordinate drift introduced when TAIR switched its default *Arabidopsis thaliana* annotation from Araport11 (on TAIR10) to TAIR12 (on Col-CC.v2, `GCA_028009825.2` / annotated INSDC release `GCA_978657495.1`) in November 2026.

## Pinned Environment & External Tools

- **Python:** `3.13` managed via [`uv`](https://docs.astral.sh/uv/) (`pyproject.toml` + `uv.lock`; includes `goatools==1.6.9`, `pyliftover==0.4.1`, `numpy`, `scipy`, `matplotlib`, `openpyxl`, `xlrd`, `python-docx`, `httpx`, `pyyaml`)
- **Whole-genome alignment:** `minimap2 2.30-r1287` (`2.31-r1302` inside `.tools/liftoff`)
- **PAF-to-UCSC `.chain` conversion:** deterministic converter in `src/tair12audit/chain.py` emitting naming variants for `1..5`, `Chr1..Chr5`, `chr1..chr5`, and INSDC accessions (`NC_003070.9..NC_003076.8` -> `OZ408683.1..OZ408687.1`)
- **Coordinate liftover verification:** `CrossMap 0.7.3`, `pyliftover 0.4.1`, and `src/tair12audit/liftcheck.py` (`ChainIndex`)
- **Gene-model liftover:** `Liftoff 1.6.3` (`mamba create -y -p .tools/liftoff -c conda-forge -c bioconda liftoff=1.6.3`)

## Quick Start

Provision all Python and Bioconda CLI dependencies in one step via `environment.yml` (or individually via `uv` + `mamba`):

```bash
mamba env create -f environment.yml && mamba activate tair12audit
uv sync --extra dev
make lint
make test
make all
make figures
make paper
make zenodo
```

## Standalone Checker (`tair12audit check`)

Check any spreadsheet (`.xlsx`, `.xls`), delimited table (`.csv`, `.tsv`, `.txt`), Word document (`.docx`), or TAIR10 interval track (`.bed`, `.bed.gz`, `.narrowPeak`) for retired/reassigned/merged TAIR12 AGIs or ambiguous/unlifted Col-CC.v2 intervals:

```bash
uv run tair12audit check my_gene_list.xlsx --output check_report.json
uv run tair12audit check my_tair10_peaks.bed.gz --output bed_report.json
```

Example JSON summary emitted by `tair12audit check`:

```json
{
  "input_type": "gene_list_container",
  "lists_detected": 1,
  "lists": [
    {
      "n_nuclear_agis": 42,
      "is_affected_in_tair12": true,
      "n_retired": 2,
      "n_reassigned": 1,
      "n_merged": 0,
      "affected_loci": ["AT1G29418", "AT2G07671", "AT4G05385"]
    }
  ]
}
```

## Make Targets

- `make lint`: Run `ruff check` across `src/` and `tests/`.
- `make test`: Run offline unit tests (`pytest`, zero network calls).
- `make day1`: Run Day 1 annotation comparison (`Table 1`), locus-history classification, and kill-test pilot.
- `make prep-stop2`: Build `Figure 1`, pilot `Figure 2`, open-access representativeness check, and `50`-AGI / `20`-list validation checks.
- `make coordinates`: Build whole-genome `TAIR10 -> Col-CC.v2` chains, run sequence-checked liftover across 1001 Genomes SNPs, Araport11 exons/introns, sampled GEO BED datasets, and `Liftoff` gene models, and render `Figure 3`.
- `make all`: Regenerate all confirmatory derived tables, statistical summaries, and figures (`A0`, `A1`, `A2`, `A3`, `A4`) from raw downloads.
- `make figures`: Regenerate manuscript `Figures 1-4` from `data/derived/`.
- `make paper`: Generate `paper/numbers.tex`, `docs/empirical/repro_manifest.json`, and compile `paper/main.pdf` and `paper/supplementary.pdf`.
- `uv run tair12audit robustness`: List-size strata, list-type screen, deduplication, and design-weighted Arm A1 estimates (also writes a 100-list sheet for manual coding).
- `uv run tair12audit consequence`: Most severe consequence of the Arm A2 SNP sample under Araport11 and TAIR12.
- `uv run tair12audit proteins-splits`: Locus-by-locus protein proteome comparison, lifted-footprint split/merge/TE decomposition, and count reconciliation against Reiser et al. (2026).
- `uv run tair12audit vignettes-attrition`: Supplement attrition breakdown, pre-Araport11 legacy AGI resolution (`GCA_000001735.1` + NCBI `gene_history`), strict liftover sensitivity, and named biological vignettes.
- `uv run tair12audit multiomics`: Granular RNA/coding biotype transitions, 5'-TSS and 3'-TES boundary shifts, opposite-strand gene-body overlaps, `Supplementary Data Sets S1-S2` (`.xlsx`/`.tsv`), and the locus lookup index with its legacy-AGI table (`dist/tair12_lookup_index/`, data only). The lookup page that reads this index is PlantGraph's, at https://plantgraph.se/tair12; refdrift does not ship it. AGIs that TAIR documents as now naming a different gene are listed in `config/tair12_moved_gene_agis.tsv` and flagged in S1 (`tair12_moved_gene_kind`).
- `uv run tair12audit enrich-null`: GO enrichment with an annotated universe and a matched random-deletion null.
- `make zenodo`: Stage the clean archival bundle (`dist/zenodo_package/` with `SHA256SUMS.txt` and `ZENODO_METADATA.json`).

## Data Policy

Third-party downloads live in `data/raw/` (git-ignored) with expected SHA-256 digests pinned in `config/sources.yaml` and `config/geo_beds.yaml`, and sampled non-pilot `PMCID`s pinned in `config/confirmatory_sample_850.json`. Every download is logged with URL, access timestamp, byte count, SHA-256 digest, and licence/terms in `logs/provenance.jsonl`. No subscriber-restricted file is redistributed. The moved-gene list `config/tair12_moved_gene_agis.tsv` is derived from TAIR's `TAIR12_name_moved_loci.tsv` (arabidopsis.org, `Genes/TAIR12_genome_release/TAIR12_validation`; TAIR12 release README, Known Issue #7) and, for three neighbour swaps, the TAIR12 FAQ. It keeps only each AGI, its kind, the TAIR12 gene now at the original copy and TAIR's sequence verdict, and its `source` column cites TAIR's file by name and SHA-256. TAIR's file itself is not redistributed.

## Archive

The data package is archived on Zenodo: https://doi.org/10.5281/zenodo.24868010 always resolves to its newest version. The package of tag `refdrift-tair12-1.0.4` (data release `refdrift-tair12-1.0.1`), the one the paper cites, is https://doi.org/10.5281/zenodo.24868011.

## Licences

- Code: MIT (`LICENSE`).
- Data (the derived tables, liftover chains, lookup index and the other data files of the Zenodo package): CC BY 4.0.
- The moved-gene flag on 70 AGIs comes from TAIR's `TAIR12_name_moved_loci.tsv` and the TAIR12 FAQ and is used under the [TAIR Terms of Use](https://phoenixbioinformatics.atlassian.net/wiki/display/COM/TAIR+Terms+of+Use). Cite Reiser et al. (2026), *Genetics* 232(4):iyaf248, doi:10.1093/genetics/iyaf248. The rest of the locus transition data comes from GenBank and RefSeq records and NCBI `gene_history`.

Details are in `LICENSES.md`.
