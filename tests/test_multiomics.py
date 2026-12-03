"""Offline unit tests for multi-omics biotype, antisense overlap, and boundary shift metrics."""

from __future__ import annotations

from pathlib import Path

from tair12audit.multiomics import (
    GranularGene,
    count_antisense_overlaps,
    parse_granular_nuclear_genes,
    summarize_granular_biotypes,
)


def test_parse_and_summarize_granular_biotypes(tmp_path: Path) -> None:
    gff11 = tmp_path / "a11.gff"
    gff11.write_text(
        "\n".join(
            [
                "NC_003070.9\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-AT1G01010;locus_tag=AT1G01010;gene=NAC001;gene_biotype=protein_coding",
                "NC_003070.9\tRefSeq\tgene\t600\t900\t.\t-\t.\tID=gene-AT1G01020;locus_tag=AT1G01020;gene_biotype=lncRNA",
                "NC_000932.1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-ATCG00010;locus_tag=ATCG00010;gene_biotype=protein_coding",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    gff12 = tmp_path / "t12.gff"
    gff12.write_text(
        "\n".join(
            [
                "OZ408683.1\tINSDC\tgene\t120\t520\t.\t+\t.\tID=AT1G01010;locus_tag=AT1G01010;Name=NAC001;biotype=protein_coding",
                "OZ408683.1\tINSDC\tncRNA_gene\t300\t550\t.\t-\t.\tID=AT1G99990;locus_tag=AT1G99990;biotype=antisense_RNA",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    g11 = parse_granular_nuclear_genes(gff11)
    g12 = parse_granular_nuclear_genes(gff12)
    assert set(g11) == {"AT1G01010", "AT1G01020"}
    assert g11["AT1G01010"].symbol == "NAC001"
    assert g11["AT1G01010"].tss == 100
    assert g11["AT1G01020"].tss == 900

    bt = summarize_granular_biotypes(g11, g12)
    assert bt["araport11_by_biotype"]["lncRNA"]["removed_in_tair12"] == 1
    assert bt["tair12_by_biotype"]["antisense_RNA"]["new_in_tair12"] == 1

    ov = count_antisense_overlaps(g12)
    assert ov["overlapped_by_opposite_strand_noncoding"]["successes"] == 1
    assert isinstance(g12["AT1G01010"], GranularGene)
