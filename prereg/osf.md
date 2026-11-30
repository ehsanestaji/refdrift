# OSF Pre-Registration: Identifier and Coordinate Drift Across the Arabidopsis TAIR12 Transition

*Final pre-registration text prepared for submission to the Open Science Framework (OSF) at STOP 2 prior to executing confirmatory Arms A1–A4.*

---

## 1. Study Information

### 1.1 Title
What the switch to TAIR12 leaves stale: identifier and coordinate drift in published *Arabidopsis thaliana* data *(or, conditional on confirmatory H1 rate: "TAIR12 retires, splits, merges or reassigns a gene named in one in N published Arabidopsis gene lists")*.

### 1.2 Authorship
Ehsan Estaji (ORCID `0009-0005-0838-228X`) and Jian-Feng Mao (ORCID `0000-0001-9735-8516`), Umeå Plant Science Centre, Department of Plant Physiology, Umeå University, SE-901 87 Umeå, Sweden.

### 1.3 Description / Background
In November 2026, The Arabidopsis Information Resource (TAIR) replaced Araport11 (on the TAIR10 nuclear assembly) with TAIR12 (on the telomere-to-telomere Col-CC.v2 assembly, `GCA_028009825.2`; annotated INSDC release `GCA_978657495.1` under `BioProject PRJEB100887`) as its default *Arabidopsis thaliana* genome annotation. Every nuclear chromosome coordinate changed, and 7,437 of 37,899 Araport11 nuclear AGI loci (19.62%) are no longer active AGI loci in TAIR12 (5,897 retired, 1,535 reassigned by sequence to repeat/TE/rRNA features, and 5 merged). No prior study has measured the proportion of published *Arabidopsis* gene lists, public genomic coordinate deposits, or public molecular databases affected by this reference switch, nor its downstream effect on Gene Ontology (GO) enrichment analyses.

### 1.4 Research Questions and Hypotheses
All quantitative placeholders (`X`, `N`, `Y`, `Z`, `K`) denote unmeasured confirmatory parameters:

- **Q0 (Descriptive baseline, completed prior to confirmatory sampling):** Partition all 37,899 Araport11 nuclear AGI loci and 35,223 top-level TAIR12 nuclear AGI loci across transition classes (`unchanged`, `model_changed` [UTR/isoform-only vs. CDS/biotype], `retired`, `split`, `merged`, `reassigned`, `new_in_tair12`).
- **Q1 / H1 (Published supplementary gene lists):** `X%` of open-access *Arabidopsis* nuclear gene lists published across 2010–2026 (`1` in `N` lists) contain at least one nuclear AGI identifier that TAIR12 retired, split, merged, or reassigned.
  - *Pre-registered secondary filter (H1b):* Repeat H1 restricted to primary identifier columns (`>= 50%` of non-empty data cells containing an AGI and column header free of prose description terms `description`, `annotation`, `symbols:`, `defline`, `definition`, `function`, `product`).
  - *Secondary outcomes:* Per-paper exposure share, per-gene-entry vs. per-list comparison, logistic regression trend across publication years 2010–2026, and breakdown by list functional category (`DEG`, `GWAS_QTL`, `ChIP_DAP`, `proteomics`, `cluster_pathway`, `unspecified`).
- **Q2 / H2 (Genomic coordinates):** `Y%` of sequence-checked features on TAIR10 nuclear coordinates (1001 Genomes SNPs, Araport11 exons and canonical `GT..AG` introns, and sampled GEO BED peak intervals) cannot be lifted unambiguously and verified against the Col-CC.v2 sequence.
- **Q3 / H3 (Public molecular databases):** `Z%` of *Arabidopsis thaliana* nuclear gene entries in Ensembl Plants, UniProtKB, STRING (taxon `3702`), and NCBI RefSeq carry stale pre-TAIR12 identifiers as of the recorded snapshot date.
- **Q4 / H4 (Downstream GO enrichment consequence):** In `K%` of `100` affected primary-ID gene lists stratified across publication years, mapping published identifiers to TAIR12 alters the top-10 enriched GO terms (`Jaccard < 1.0`) or moves at least one GO term across Benjamini-Hochberg `FDR = 0.05`.

---

## 2. Design and Data Sources

### 2.1 Study Design
Observational, strictly mechanical computational audit. Stale identifiers are described neutrally as "stale" or "changed in TAIR12"; no biological claim of any individual study is adjudicated.

### 2.2 Reference Annotation Files (Pinned SHA-256 Digests)
- **TAIR12 on Col-CC.v2 (`BioProject PRJEB100887` / `GCA_978657495.1`):**
  - `GCA_978657495.1_TAIR12_genomic.gff.gz` (`sha256: 356020254d6121b6ec154cc450e7433caf2acf71ab2f977c7834a08ac1890812`)
  - `GCA_978657495.1_TAIR12_genomic.fna.gz` (`sha256: 305730131386cf53043ae26d6d209ca938066ee2a63b0c71505f28ab16146657`)
- **Araport11 on TAIR10.1 (`GCF_000001735.4`):**
  - `GCF_000001735.4_TAIR10.1_genomic.gff.gz` (`sha256: d6a3aa3c00df97cf0a458608572fbe721424a4740e64e9ddef9398c4eef7db5f`)
  - `GCF_000001735.4_TAIR10.1_genomic.fna.gz` (`sha256: a182f3c71662973dc636cacd7722588c9bbe3c8ea6ce62b1bae7dac940545d47`)
- *Optional overlay:* If `TAIR12_locushistory.txt` is supplied locally under institutional TAIR terms, its curator `split`/`merged` sub-labels refine the `retired`/`merged` partition without altering the total `7,437` removed/merged Araport11 locus set; subscriber-restricted tables are never redistributed.

---

## 3. Sampling Plan and Pilot Exclusion

### 3.1 Disclosure of Day 1 Kill-Test Pilot
Prior to filing this registration, a pre-specified Day 1 kill test (`seed = 20261130`, decision threshold `5.0%`) evaluated `45` open-access Europe PMC articles (`8` articles containing `61` qualifying lists; `14 / 61 = 23.0%` all-column affected, `9 / 48 = 18.8%` primary-ID-column affected). All `45` Day 1 pilot PMCIDs (`data/derived/day1/pilot_pmcids.txt`) are **permanently excluded** from the confirmatory Arm A1 sample.

### 3.2 Confirmatory Arm A1 Sample (`seed = 20261204`)
- **Sampling frame:** Europe PMC open-access articles matching `"Arabidopsis thaliana" AND OPEN_ACCESS:y AND IN_EPMC:y AND HAS_SUPPL:y` across each publication year `2010` through `2026`, excluding the `45` pilot PMCIDs.
- **Fixed confirmatory sample size:** Stratified random sample of **`50` candidate articles per year × `17` years = `850` candidate articles** (`seed = 20261204`), downloaded via `{PMCID}/supplementaryFiles` (size cap `40 MB` per archive; all flow denominators logged). Based on the `17.8%` pilot yield, `850` candidate articles are projected to yield `~150` articles with qualifying gene lists and `~900–1,100` qualifying lists.
- **Open-access bias check:** Report the annual and overall open-access share among all `"Arabidopsis thaliana"` Europe PMC articles (`2010–2026`) and compare the top-journal distributions between all articles and open-access articles.

### 3.3 Confirmatory Arm A2 Sample (`seed = 20261204`)
- Whole-genome `TAIR10 -> Col-CC.v2` alignment (`minimap2 -cx asm5`, converted to UCSC `.chain` with explicit chromosome alias table covering `1..5`, `Chr1..Chr5`, `NC_003070.9..NC_003076.8`, `CP116280.1..CP116284.1`, and `OZ408683.1..OZ408687.1`).
- Features evaluated: (i) random stratified sample of `100,000` nuclear biallelic SNPs from the 1001 Genomes TAIR10 VCF (`20,000` per chromosome); (ii) all Araport11 nuclear exons and canonical `GT..AG` splice-site introns; (iii) `25` public Arabidopsis GEO ChIP-seq / ATAC-seq / DAP-seq BED peak files deposited on TAIR10 coordinates (`seed = 20261204`); and (iv) `Liftoff` gene-model transfer concordance against TAIR12.

### 3.4 Confirmatory Arm A3 Snapshot
- Full nuclear AGI inventories extracted from public releases of Ensembl Plants (release 63), UniProtKB (reference proteome `UP000006548` / taxon `3702`), STRING (`v12.0`, taxon `3702`), and NCBI RefSeq (`GCF_000001735.4`), each recorded with exact release version and access date.

### 3.5 Confirmatory Arm A4 Sample (`seed = 20261204`)
- Stratified random sample of `100` affected primary-ID nuclear gene lists (up to `500` genes per list to match standard functional enrichment list sizes; if fewer than `100` exist inside the `850`-article H1 sample, draw supplemental lists from the remaining stratified queue solely for H4 without modifying H1).

---

## 4. Variables, Transformations, and Statistical Plan

1. **AGI Extraction:** Case-insensitive `\bAT([1-5CM])G(\d{5})(?:\.(\d+))?\b`; nuclear loci `AT[1-5]G\d{5}` deduplicated per column; organellar `AT[CM]G\d{5}` counted separately and excluded from headlines.
2. **Gene-List Unit:** One spreadsheet worksheet column or delimited/Word table column containing `>= 10` distinct nuclear AGIs (`.xlsx`, `.xls`, `.csv`, `.tsv`, `.txt`, `.docx`, including nested `.zip`/`.gz` containers).
3. **Primary Endpoint (`H1`):** Binary indicator `is_affected = 1` iff the list contains `>= 1` nuclear AGI in `{retired, split, merged, reassigned}`. `model_changed` lists reported separately.
4. **Coordinate Verification (`H2`):** Each feature classified as `lifted_checked` (unique placement; SNP ref allele matches Col-CC.v2 base; intron preserves `GT..AG` dinucleotides), `lifted_failed_check`, `ambiguous` (`>= 2` target blocks), or `unlifted`.
5. **GO Enrichment Rules (`H4`):** Offline Fisher's exact test + Benjamini-Hochberg FDR (`goatools`, pinned `go-basic.obo` and Arabidopsis GAF release). Primary mapping rule: drop `retired`/`reassigned` AGIs, expand `split` AGIs to all nuclear TAIR12 child AGIs, collapse `merged` AGIs to the single merged TAIR12 AGI (deduplicated). Sensitivity rule: drop `split` AGIs. Endpoints: top-10 GO term Jaccard index and count of terms crossing `FDR = 0.05` in either direction (reported neutrally as discrepancy, never labelling either set biologically "correct").
6. **Inference:** Wilson 95% score intervals for single-level proportions; paper-clustered nonparametric bootstrap (`10,000` replicates, `seed = 20261204`) wherever papers contribute multiple lists; unpenalized logistic regression with likelihood-ratio $\chi^2_1$ test and paper-clustered bootstrap CI for publication-year trends; Clopper-Pearson exact 95% binomial CIs for manual/oracle validation checks (`50` AGIs, `20` lists).
