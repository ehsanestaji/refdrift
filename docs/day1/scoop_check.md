# Day 1 Scoop Check (2026-11-29)

## Summary Verdict
**No scoop identified.** No published article, preprint, repository, or TAIR page measures TAIR12 identifier staleness in published supplementary gene lists, sequence-checked coordinate liftover failures across public deposits, stale pre-TAIR12 identifiers in external databases/knowledge graphs, or downstream Gene Ontology (GO) enrichment shifts.

## Source-by-Source Findings

1. **Europe PMC and bioRxiv (`2026-01-01` to `2026-11-29`, `"TAIR12" OR "Col-CC"`)**
   - Europe PMC open-access search returned **9** works; OpenAlex full-index search for `"TAIR12"` (2025–2026) returned **20** works; bioRxiv `plant_biology` browse (`2026-11-01` to `2026-11-29`) returned **0** additional TAIR12/Col-CC preprints.
   - Closest works:
     - Reiser et al. (2026), *Genetics* (`https://doi.org/10.1093/genetics/iyaf248`, `https://europepmc.org/article/PMC/PMC13050198`): TAIR database/UI overhaul and overview of the community TAIR12 reannotation effort.
     - *GeneArbiter* preprint (2026-11-27, `https://doi.org/10.64898/2026.11.26.769510`): annotation-updating method benchmarked on rice MH63 and TAIR12 gene-model retention (`97.54%` of protein-coding models); does not audit published literature, coordinate deposits, or external databases.
     - Community TAIR12 auxiliary resources: `noborilab/TAIR12_blacklist` (`https://doi.org/10.5281/zenodo.20084759`), `Enhanced TAIR12 annotation (From AraBase)` (`https://doi.org/10.6084/m9.figshare.33112340`), and `ajo2995/trace_tair12` (transcript ranking).

2. **OpenAlex works citing Abeysooriya et al. 2021 (`https://doi.org/10.1371/journal.pcbi.1008984`, `W3183904002`) in 2025–2026**
   - **19** citing works retrieved via OpenAlex (`data/raw/scoop_check/oa_citing_abeysooriya_2025_2026.json`). None studies *Arabidopsis* annotation transitions or retired locus identifiers.
   - Closest software citation: `genevintage` v0.1.3 (CRAN, 2026-10-20, `https://doi.org/10.32614/cran.package.genevintage`), an R package that infers vertebrate/Ensembl/GENCODE release versions from gene lists and repairs spreadsheet-corrupted symbols (`SEPT9` -> `9-Sep`). Worth citing as complementary methodology.

3. **Mark Ziemann lab GitHub repositories**
   - `https://github.com/markziemann/GeneNameErrors2020`: latest commit `2026-07-17` (`"fields have changed"`), still restricted to Excel symbol-to-date conversions.
   - Checked the 15 most recently pushed repositories under `https://github.com/markziemann` through `2026-11-28` (`pathway_confint`, `RN4CB`, `dee2`, etc.); none addresses TAIR12 or reference annotation retirement.

4. **TAIR News, FAQ, and "TAIR12: What Changed"**
   - Inspected `TAIR12: What Changed` (`https://phoenixbioinformatics.atlassian.net/wiki/spaces/COM/pages/1400373256/TAIR12+What+Changed`, updated `2026-11-24`) and `Genome Annotation at TAIR` (`https://phoenixbioinformatics.atlassian.net/wiki/spaces/COM/pages/42216279/Genome+Annotation+at+TAIR`, updated `2026-11-17`).
   - TAIR's primary TAIR12 manuscript remains in preparation (`BioProject PRJEB100887`).
   - TAIR reports internal release statistics: **7,432** Araport11 AGI genes removed (**1,128** protein-coding, **2,669** TE genes, **227** pseudogenes, plus ncRNAs), **4,880** new AGI genes added, **16** merges, **8** splits, **1,377** broad-category reclassifications under the same AGI, **67** tandem-array AGIs moved to neighboring copies, **3** AGIs reassigned to a neighboring retired gene's model (`AT1G29179`, `AT5G05420`, `AT1G19715`), **3** four-digit AGIs (`AT1G3408`, `AT1G3695`, `AT3G4412`), **4,883** rRNA genes (`AT[1-5]R\d{6}`), and ~1% (~37,000 / 3.4M) of internal TAIR clone/polymorphism coordinates unlifted. TAIR has not audited published gene lists, external databases, GEO/1001G files, or GO enrichment.

5. **GitHub and Biostars Liftover Chain Search**
   - Public GitHub repository search (`q=TAIR12`, 8 repositories) and Biostars queries found **no** publicly distributed, sequence-validated `TAIR10 -> Col-CC.v2` chain file. Moreover, INSDC carries two distinct chromosome-naming conventions for the identical Col-CC.v2 nuclear sequence: `CP116280.1`–`CP116284.1` (`1`–`5`) in `GCA_028009825.2` vs. `OZ408683.1`–`OZ408687.1` (`Chr1`–`Chr5`) in `GCA_978657495.1` (`TAIR12`), reinforcing the utility of shipping a chromosome-alias-aware chain and validator.
