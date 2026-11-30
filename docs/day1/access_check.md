# Day 1 Data Access and Licensing Check (2026-11-29)

## 1. Direct `arabidopsis.org` Download Endpoints
- **Checked URLs:**
  - `https://www.arabidopsis.org/download/list?dir=Genes%2FTAIR12_genome_release`
  - `https://www.arabidopsis.org/download/file?path=Genes%2FTAIR12_genome_release%2FREADME.md`
  - `https://jbrowse2.arabidopsis.org/config.json`
- **Outcome:** Direct programmatic HTTP requests return **`HTTP 403 Forbidden`** (`server: awselb/2.0`, 118-byte response).
- **Explanation & Terms:** Per Reiser et al. 2026 (*Genetics*, `https://doi.org/10.1093/genetics/iyaf248`, `PMC13050198`), TAIR enforces AWS WAF Bot Control on `*.arabidopsis.org` alongside its usage-based subscription model (institutional IP subscriptions, or 50 annual ORCID units per registered individual; 1-year-old `Public_Data_Releases` under CC-BY). Per project guardrails (Section 7), no attempt was made to bypass WAF or access gates. If `TAIR12_locushistory.txt` or `TAIR12v1Feb26_vs_Araport11_nuclearchrom.tsv` are downloaded manually via an institutional browser session into `data/raw/tair12/`, derived tables from subscriber-restricted files must not be redistributed unless their README explicitly permits it (publish regeneration code instead).
- **Public TAIR Documentation:** TAIR's Confluence documentation REST API (`https://phoenixbioinformatics.atlassian.net/wiki/spaces/COM/pages/1400373256/TAIR12+What+Changed`) is publicly readable (`HTTP 200`).

## 2. Unrestricted Public Copy of TAIR12 at NCBI / ENA (INSDC)
- **`GCA_028009825.2` (`Col-CC`, `BioProject PRJNA915353`):** Public sequence assembly (`1`–`5`, `CP116280.1`–`CP116284.1`), **no annotation attached** (`annotation_info: null`).
- **`GCA_978657495.1` (`TAIR12`, `BioProject PRJEB100887`):** **Publicly available (`HTTP 200`)** at `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/978/657/495/GCA_978657495.1_TAIR12/` (submitted by TAIR via ENA, released `2026-02-09`).
  - Contains identical nuclear chromosome lengths (`32,637,894`, `27,782,540`, `26,149,336`, `25,768,865`, `30,142,610` bp; accessions `OZ408683.1`–`OZ408687.1`, named `Chr1`–`Chr5`) plus the complete TAIR12 GFF3 (`GCA_978657495.1_TAIR12_genomic.gff.gz`, SHA-256 `356020254d6121b6ec154cc450e7433caf2acf71ab2f977c7834a08ac1890812`), GTF, CDS, RNA, protein FASTA, and feature tables.
  - Verified exact match to TAIR's published count of **26,867** nuclear protein-coding genes and the three 4-digit AGIs (`AT1G3408`, `AT1G3695`, `AT3G4412`).
  - **Terms:** Unrestricted INSDC open data / public domain. Reiser et al. (2026) explicitly state: *"Any resources, including TAIR, that want to incorporate the new annotation should download the information directly from GenBank, using that as the central source of truth. This ensures that the work that was done as a community effort is available without any restrictions."*

## 3. Public Pre-TAIR12 Reference Annotations (Araport11 on TAIR10)
- **NCBI RefSeq `GCF_000001735.4` (`TAIR10.1`):** Publicly available (`HTTP 200`, public domain; SHA-256 `d6a3aa3c00df97cf0a458608572fbe721424a4740e64e9ddef9398c4eef7db5f`), containing **37,902** top-level nuclear AGI loci (including protein-coding, lncRNA, pseudogene, and transposable-element gene loci). Notably, NCBI Datasets `reference_only=true` for taxon `3702` still designates `GCF_000001735.4` (`TAIR10.1`) as the RefSeq reference genome as of `2026-11-29`.
- **Ensembl Plants Release 63 (`current` as of `2026-11-29`):** Publicly available (`HTTP 200`, `Arabidopsis_thaliana.TAIR10.63.gff3.gz`, SHA-256 `39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903`); verified that Ensembl Plants still serves *Arabidopsis thaliana* on `TAIR10` / `Araport11`.
