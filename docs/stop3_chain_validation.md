# STOP 3 Report: Whole-Genome `TAIR10 -> Col-CC.v2` Chain Build & Sequence Verification

## 1. Whole-Genome Alignment & Chain Coverage
- **Reference (source):** `TAIR10.1` nuclear assembly (`GCF_000001735.4`, `119,146,348 bp`)
- **Target:** `Col-CC.v2` / `TAIR12` nuclear assembly (`GCA_978657495.1` / `GCA_028009825.2`, `142,481,245 bp`; `+23,334,897 bp` added primarily in centromeres and rDNA arrays)
- **Alignment & chain conversion:** `minimap2 2.30-r1287` (`-cx asm5 --secondary=yes -N 5 -p 0.8`), converted deterministically (`min_alignment_block_bp = 1,000`) to four UCSC `.chain` naming variants (`1..5`, `Chr1..Chr5`, `chr1..chr5`, and INSDC `NC_003070.9..NC_003076.8 -> OZ408683.1..OZ408687.1`), verified with both `CrossMap 0.7.3` and `pyliftover 0.4.1`.
- **TAIR10 nuclear base coverage (`1,712` chains: `1,696` primary, `16` secondary):**
  - **Unique 1-to-1 coverage:** `118,062,312 / 119,146,348 bp` (**`99.090%`**; per-chromosome range `98.391%` on Chr1 to `99.596%` on Chr4)
  - **Multi-chain / duplicated target blocks:** `328,661 / 119,146,348 bp` (**`0.276%`**)
  - **Unaligned TAIR10 sequence:** `755,375 / 119,146,348 bp` (**`0.634%`**)
  - **Total non-1:1 TAIR10 bases:** `1,084,036 / 119,146,348 bp` (**`0.910%`**, consistent with TAIR's ~1% unlifted feature estimate). Downstream of the newly assembled `NOR2` rDNA array, Chr2 coordinates shift by approximately `+8.02 Mb`.

## 2. Sequence-Checked Feature Liftover Outcomes (`seed = 20261204`)

| Feature class | Total evaluated | Lifted & checked | Lifted, failed check | Ambiguous (`>=2` targets) | Unlifted | Non-unambiguous / failed (`Y%`) | 95% CI |
|---|---:|---:|---:|---:|---:|---:|---|
| 1001 Genomes biallelic SNPs (`20k`/chr) | `100,000` | `99,824` | `7` | `76` | `93` | **`0.18%`** (`176 / 100,000`) | Wilson `[0.15%, 0.20%]` |
| Araport11 nuclear exons | `202,860` | `202,394` | `77` | `119` | `270` | **`0.23%`** (`466 / 202,860`) | Wilson `[0.21%, 0.25%]` |
| Araport11 canonical `GT..AG` introns | `134,015` | `133,843` | `12` | `47` | `113` | **`0.13%`** (`172 / 134,015`) | Wilson `[0.11%, 0.15%]` |
| Deposited GEO BED peaks (`24` TAIR10 series)* | `141,745` | `141,161` | `122` | `184` | `278` | **`0.41%`** (`584 / 141,745`) | Wilson `[0.38%, 0.45%]`; series cluster bootstrap `[0.07%, 1.12%]` |
| Chain-lifted Araport11 CDS vs TAIR12 CDS | `26,211` | `17,046` | `9,149` | `5` | `11` | **`34.97%`** (`9,165 / 26,211`) | Wilson `[34.39%, 35.55%]` |
| `Liftoff v1.6.3` genes vs TAIR12 gene model | `30,461` | `18,064` | `12,323` | `57` | `17` | **`40.70%`** (`12,397 / 30,461`) | Wilson `[40.15%, 41.25%]` |

*\*Note on GEO BED series:* `25` *Arabidopsis thaliana* GEO GSE series (`2011–2025`, `seed = 20261204`) were downloaded and SHA-256 pinned in `config/geo_beds.yaml`; `24` passed TAIR10 coordinate bounds (`>= 10` nuclear intervals within TAIR10 chromosome lengths), while `1` (`GSE192568`, coverage header table exceeding TAIR10 chromosome bounds / non-TAIR10 coordinates) was flagged and excluded automatically. Heterochromatic ChIP/accessibility datasets (`GSE197357` `24.14%`, `GSE132563` `pHDA6` `5.74%`, `GSE45213` `2.35%`) account for the majority of BED liftover failures, whereas euchromatic TF ChIP-seq series exhibit `< 0.3%` failure.

## 3. Spatial Distribution & Structural Interpretation
- Across `100 kb` windows of TAIR10 (`data/derived/coordinates/spatial_failure_bins_100kb.tsv`, `paper/figures/fig3_coordinates.pdf`), interval/point liftover failures concentrate sharply inside `CEN1`–`CEN5`, `NOR2`/`NOR4`, and the Chr5 pericentromeric knob/rDNA block (~14.4 Mb), while euchromatic chromosome arms exhibit near-zero failure.
- Conversely, even where coordinates lift cleanly (`99.76%` unique `Liftoff` placement), `34.97%` of retained coding genes (`9,165 / 26,211`) have updated CDS coordinates in TAIR12 and `40.70%` (`12,397 / 30,461`) of `Liftoff`-transferred nuclear gene models differ from TAIR12's long-read re-annotation—demonstrating that coordinate liftover of Araport11 cannot substitute for native TAIR12 adoption.
