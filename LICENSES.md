# Licences

## Code: MIT

The `tair12audit` source code, its tests and its build files are under the MIT License. The text is in `LICENSE`.

## Data: CC BY 4.0

The data are under the Creative Commons Attribution 4.0 International licence (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). They are the locus transition tables (Supplementary Data Sets S1 and S2) and the other derived tables, the TAIR10-to-Col-CC.v2 liftover chains, and the locus lookup index. In the Zenodo package they are in `tables/`, `chains/` and `tair12_lookup_index/`. In the repository they are built into `data/derived/` and `dist/tair12_lookup_index/` from the lists in `config/`.

Credit: Ehsan Estaji and Jian-Feng Mao, refdrift, https://github.com/ehsanestaji/refdrift.

## TAIR

One field comes from TAIR: the flag for an AGI that now names a different gene copy (`tair12_moved_gene_kind` in Supplementary Data Set S1, `mv` in the lookup index, and the list `tair12_moved_gene_agis.tsv`). It covers 70 AGIs: 67 from TAIR's `TAIR12_name_moved_loci.tsv` (arabidopsis.org, `Genes/TAIR12_genome_release/TAIR12_validation`) and 3 neighbour swaps from the TAIR12 FAQ. It is used under the TAIR Terms of Use: https://phoenixbioinformatics.atlassian.net/wiki/display/COM/TAIR+Terms+of+Use. TAIR's file itself is not redistributed. Cite TAIR as:

Reiser L, Proia A, Bakker E, Subramaniam S, Khosa K, Sawant S, Chen X, Prithvi T, Berardini TZ. Recent major changes to TAIR: updates to the database, website, and Arabidopsis genome. Genetics 232(4):iyaf248 (2026). doi:10.1093/genetics/iyaf248

The rest of the locus transition data comes from the public GenBank and RefSeq records GCA_978657495.1, GCF_000001735.4 and GCA_000001735.1 and from NCBI gene_history. TAIR's subscriber locus history was not used. This work is not endorsed by TAIR or Phoenix Bioinformatics.
