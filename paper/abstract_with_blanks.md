# Abstract Skeleton (With Unmeasured Confirmatory Placeholders)

*Target venue format: Plant Physiology, Research Report (< 3,000 words main text, <= 5 figures/tables, < 30 references). Placeholders `[X]`, `[N]`, `[Y]`, `[Z]`, `[K]` remain blank until OSF registration is filed at STOP 2.*

## Candidate Titles
- **Option A (if confirmatory rate is large):** *TAIR12 retires, splits, merges or reassigns a gene named in one in `[N]` published Arabidopsis gene lists*
- **Option B (general):** *What the switch to TAIR12 breaks: identifier and coordinate drift in published Arabidopsis data*

## Abstract (158 words)

In November 2026, The Arabidopsis Information Resource (TAIR) replaced Araport11 on the TAIR10 assembly with TAIR12 on the telomere-to-telomere Col-CC.v2 assembly as its default *Arabidopsis thaliana* genome annotation, shifting every nuclear chromosome coordinate and retiring, splitting, merging, or reassigning 7,437 of 37,899 (19.6%) Araport11 nuclear locus identifiers. We measured what this reference transition leaves stale across open-access supplementary gene lists published from 2010 to 2026, public genomic coordinate deposits, and public molecular databases. Across `[M]` published nuclear gene lists from `[P]` articles, `[X]%` (95% CI `[X_lo]–[X_hi]%`, roughly one in `[N]`) contain at least one identifier retired, split, merged, or reassigned in TAIR12, and remapping alters enriched Gene Ontology terms across `FDR = 0.05` or top-10 rankings in `[K]%` of sampled affected lists. In coordinate liftover to Col-CC.v2, `[Y]%` of sequence-checked TAIR10 features fail unique placement or sequence verification, clustering in newly resolved pericentromeric and ribosomal DNA regions, while `[Z_min]–[Z_max]%` of *Arabidopsis* nuclear gene records in Ensembl Plants, UniProtKB, STRING, and NCBI RefSeq still carry stale pre-TAIR12 identifiers. We release a sequence-checked identifier transition table, a validated TAIR10-to-Col-CC.v2 liftover chain covering INSDC chromosome naming variants, and a command-line checker, and recommend mandatory reporting of annotation release versions alongside reference assemblies.
