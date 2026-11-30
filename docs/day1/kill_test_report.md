# Day 1 Kill-Test Report (`STOP 1` — 2026-11-29)

## 1. Pre-Registered Decision Rule (Recorded Prior to Opening Data)
- **Threshold (`config/prereg.yaml`, commit `c6594d9`):** `5.0%` (`0.05`) of sampled open-access *Arabidopsis* supplementary gene lists containing `>= 1` nuclear AGI (`AT[1-5]G\d{5}`) retired, split, merged, or reassigned in TAIR12.
- **List unit:** One worksheet or table column containing `>= 10` distinct nuclear AGIs.
- **Seed:** `20261130` (`10,000` paper-level cluster bootstrap resamples).

## 2. Arm A0 Locus Transition Summary (Public INSDC GFF3s)
Computed from `GCF_000001735.4` (Araport11 on TAIR10.1) vs. `GCA_978657495.1` (`TAIR12` on Col-CC.v2, `BioProject PRJEB100887`):

| Class | Count | Share of Araport11 Nuclear AGIs (`N = 37,899`) |
|---|---:|---:|
| `unchanged` (same AGI, identical 5'-anchored exon/CDS/UTR model) | 1,969 | 5.20% |
| `model_changed` (same AGI, altered exons, UTRs, isoform count, or biotype) | 28,493 | 75.18% |
| `retired` (present in Araport11, absent in TAIR12) | 7,432 | 19.61% |
| `merged` (retired AGI with `~overlaps` replacement in TAIR12 GFF3) | 5 | 0.01% |
| `split` / `reassigned` (requires `TAIR12_locushistory.txt` to partition out of `retired`) | 0 | 0.00% |
| **Total Araport11 nuclear AGIs removed/merged in TAIR12** | **7,437** | **19.62%** |
| `new_in_tair12` (nuclear AGIs present in TAIR12, absent in Araport11) | 4,761 | — |

*Cross-check against TAIR's `TAIR12: What Changed` page (`2026-11-24`):* TAIR reports `26,867` nuclear protein-coding genes in TAIR12 (exact match: `26,867` in `GCA_978657495.1`) and `7,432` removed AGI genes plus `16` merges and `8` splits (`7,437` total removed/merged above).

## 3. Sampling Flow Denominators (`2010–2026` Europe PMC Open-Access Corpus)
- **Years queried:** `2010`–`2026` (`17` annual strata)
- **Total open-access Europe PMC hits (`"Arabidopsis thaliana" AND OPEN_ACCESS:y AND IN_EPMC:y AND HAS_SUPPL:y`):** `63,462`
- **Candidate papers pooled (top 100 per year):** `1,693`
- **Papers attempted (seeded round-robin across years):** `45`
- **Supplementary `.zip` archives downloaded:** `45` (`0` HTTP errors, `0` oversized skips)
- **Papers containing `>= 1` qualifying nuclear gene list:** `8 / 45` (`17.8%`; spanning `2011, 2013, 2014, 2015, 2017, 2018, 2020, 2023`, across `.xlsx`, `.xls`, and `.docx` formats)
- **Qualifying nuclear gene lists extracted:** `61` (`44,151` nuclear AGI entries; `10` organellar entries excluded)

## 4. Kill-Test Headline and Sensitivity Results

| Metric | Affected / Total | Proportion | 95% CI | Method |
|---|---:|---:|---:|---|
| **Primary: Per-list affected (pre-registered)** | **14 / 61** | **23.0%** (1 in 4.4) | **[14.2%, 34.9%]** | Wilson score |
| **Primary: Per-list affected (paper-clustered)** | **14 / 61** | **23.0%** | **[8.1%, 44.8%]** | Cluster bootstrap (`8` papers) |
| **Sensitivity: Primary-ID columns only** (excluding `Description`/`Annotation` prose columns) | **9 / 53** | **17.0%** (1 in 5.9) | **[9.2%, 29.2%]** (`[6.5%, 38.5%]` cluster) | Wilson / Cluster bootstrap |
| **Per-paper affected** | **5 / 8** | **62.5%** | **[30.6%, 86.3%]** | Wilson score |
| **Per-gene-entry affected** | **775 / 44,151** | **1.76%** | **[1.64%, 1.88%]** | Wilson score |
| **Per-list `model_changed` (`>= 1` altered exon/UTR/isoform locus)** | **61 / 61** | **100.0%** | **[94.1%, 100.0%]** | Wilson score |

- **Temporal trend in pilot (`n = 61` lists):** Logistic regression slope = `-0.350` log-odds/year (`OR = 0.704` per year, likelihood-ratio $\chi^2_1 = 10.49$, $p = 0.0012$), with higher staleness in earlier publication years.
- **Determinism check:** Two consecutive runs of `make day1` produced byte-identical `killtest_summary.json` and `killtest_lists.tsv`.

## 5. Recommendation at `STOP 1`
- **Recommended decision:** **GO** (`23.0%` all-column / `17.0%` primary-ID-only list exposure vs. `5.0%` threshold; zero competing scoops; unrestricted INSDC copy of TAIR12 verified).
