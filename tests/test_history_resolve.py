"""Offline fixture tests for Arm A0 locus classification and Arm A1 list resolution."""

from __future__ import annotations

from pathlib import Path

import pytest

from tair12audit.extract import ExtractedGeneList
from tair12audit.history import build_a0_map
from tair12audit.resolve import PaperGeneList, resolve_gene_list, summarize_resolved_lists

ARAPORT11_FIXTURE = """\
##gff-version 3
NC_003070.9\tAraport11\tgene\t1000\t2000\t.\t+\t.\tID=gene-AT1G01010;gene_biotype=protein_coding;locus_tag=AT1G01010
NC_003070.9\tAraport11\tmRNA\t1000\t2000\t.\t+\t.\tID=rna-1;Parent=gene-AT1G01010
NC_003070.9\tAraport11\texon\t1000\t1400\t.\t+\t.\tID=ex-1;Parent=rna-1
NC_003070.9\tAraport11\texon\t1600\t2000\t.\t+\t.\tID=ex-2;Parent=rna-1
NC_003070.9\tAraport11\tCDS\t1100\t1400\t.\t+\t0\tID=cds-1;Parent=rna-1
NC_003070.9\tAraport11\tCDS\t1600\t1900\t.\t+\t0\tID=cds-2;Parent=rna-1
NC_003070.9\tAraport11\tgene\t3000\t4000\t.\t-\t.\tID=gene-AT1G01020;gene_biotype=protein_coding;locus_tag=AT1G01020
NC_003070.9\tAraport11\tmRNA\t3000\t4000\t.\t-\t.\tID=rna-2;Parent=gene-AT1G01020
NC_003070.9\tAraport11\texon\t3000\t4000\t.\t-\t.\tID=ex-3;Parent=rna-2
NC_003070.9\tAraport11\tCDS\t3200\t3800\t.\t-\t0\tID=cds-3;Parent=rna-2
NC_003070.9\tAraport11\tgene\t5000\t5500\t.\t+\t.\tID=gene-AT1G01030;gene_biotype=protein_coding;locus_tag=AT1G01030
NC_003070.9\tAraport11\tpseudogene\t6000\t6500\t.\t+\t.\tID=gene-AT1G01040;gene_biotype=pseudogene;locus_tag=AT1G01040
NC_003070.9\tAraport11\tgene\t7000\t7500\t.\t+\t.\tID=gene-AT1G01050;gene_biotype=protein_coding;locus_tag=AT1G01050
NC_037304.1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-ATMG00010;gene_biotype=protein_coding;locus_tag=ATMG00010
"""

# AT1G01010 shifted by +5000 bp on Col-CC.v2 with identical exon/CDS offsets -> unchanged
# AT1G01020 shifted by +5000 bp but exon shortened -> model_changed
# AT1G01030 absent (retired)
# AT1G01040 absent (split in locushistory into AT1G99001, AT1G99002)
# AT1G01050 absent (merged in locushistory into AT1G01010)
# AT1G99001, AT1G99002 new in TAIR12
TAIR12_FIXTURE = """\
##gff-version 3
OZ408683.1\tTAIR12\tgene\t6000\t7000\t.\t+\t.\tID=gene-TAIR12_TAIR12_AT1G01010;gene_biotype=protein_coding;locus_tag=TAIR12_TAIR12_AT1G01010
OZ408683.1\tTAIR12\tmRNA\t6000\t7000\t.\t+\t.\tID=rna-1;Parent=gene-TAIR12_TAIR12_AT1G01010
OZ408683.1\tTAIR12\texon\t6000\t6400\t.\t+\t.\tID=ex-1;Parent=rna-1
OZ408683.1\tTAIR12\texon\t6600\t7000\t.\t+\t.\tID=ex-2;Parent=rna-1
OZ408683.1\tTAIR12\tCDS\t6100\t6400\t.\t+\t0\tID=cds-1;Parent=rna-1
OZ408683.1\tTAIR12\tCDS\t6600\t6900\t.\t+\t0\tID=cds-2;Parent=rna-1
OZ408683.1\tTAIR12\tgene\t8100\t9000\t.\t-\t.\tID=gene-TAIR12_TAIR12_AT1G01020;gene_biotype=protein_coding;locus_tag=TAIR12_TAIR12_AT1G01020
OZ408683.1\tTAIR12\tmRNA\t8100\t9000\t.\t-\t.\tID=rna-2;Parent=gene-TAIR12_TAIR12_AT1G01020
OZ408683.1\tTAIR12\texon\t8100\t9000\t.\t-\t.\tID=ex-3;Parent=rna-2
OZ408683.1\tTAIR12\tCDS\t8200\t8800\t.\t-\t0\tID=cds-3;Parent=rna-2
OZ408683.1\tTAIR12\tgene\t12000\t12500\t.\t+\t.\tID=gene-TAIR12_TAIR12_AT1G99001;gene_biotype=protein_coding;locus_tag=TAIR12_TAIR12_AT1G99001
OZ408683.1\tTAIR12\tgene\t13000\t13500\t.\t+\t.\tID=gene-TAIR12_TAIR12_AT1G99002;gene_biotype=protein_coding;locus_tag=TAIR12_TAIR12_AT1G99002
"""

LOCUSHISTORY_FIXTURE = """\
AT1G01040\tTAIR12\tobtained_earlier\t2016-06-01\t
AT1G01040\tTAIR12\tsplit\t2026-02-01\tAT1G99001 AT1G99002
AT1G01050\tTAIR12\tmergeobsolete\t2026-02-01\tAT1G01010
AT2G88888\tTAIR9\tobsoleted\t2009-06-01\t
"""


def test_build_a0_map_and_list_resolution(tmp_path: Path) -> None:
    a11_path = tmp_path / "a11.gff3"
    t12_path = tmp_path / "t12.gff3"
    lh_path = tmp_path / "TAIR12_locushistory.txt"
    a11_path.write_text(ARAPORT11_FIXTURE, encoding="utf-8")
    t12_path.write_text(TAIR12_FIXTURE, encoding="utf-8")
    lh_path.write_text(LOCUSHISTORY_FIXTURE, encoding="utf-8")

    a0 = build_a0_map(a11_path, t12_path, lh_path)
    summary = a0.summary_counts()
    assert summary["araport11_total_nuclear"] == 5
    assert summary["unchanged"] == 1
    assert summary["model_changed"] == 1
    assert summary["retired"] == 1
    assert summary["split"] == 1
    assert summary["merged"] == 1
    assert summary["new_in_tair12"] == 2

    assert a0.classify("AT1G01040").targets == ("AT1G99001", "AT1G99002")
    assert a0.classify("AT1G99001").status == "new_in_tair12"
    # Pre-Araport11 TAIR9 obsoleted gene not in Araport11 or TAIR12 is not counted as a TAIR12 event
    assert a0.classify("AT2G88888").status == "not_found"

    ext_affected = ExtractedGeneList(
        source_file="s1.xlsx",
        sheet_or_table="Sheet1",
        column_index=0,
        column_header="DEG_list",
        list_type="DEG",
        nuclear_loci=("AT1G01010", "AT1G01020", "AT1G01040", "AT2G88888"),
        organellar_loci=("ATMG00010",),
        isoform_tokens=(),
        total_agi_mentions=5,
    )
    ext_clean = ExtractedGeneList(
        source_file="s2.xlsx",
        sheet_or_table="Sheet1",
        column_index=0,
        column_header="Targets",
        list_type="ChIP_DAP",
        nuclear_loci=("AT1G01010", "AT1G01020", "AT1G99001"),
        organellar_loci=(),
        isoform_tokens=(),
        total_agi_mentions=3,
    )

    r1 = resolve_gene_list(
        PaperGeneList("PMC1", "PMC1", None, 2018, "Plant Physiol", ext_affected), a0
    )
    r2 = resolve_gene_list(PaperGeneList("PMC2", "PMC2", None, 2024, "Plant Cell", ext_clean), a0)
    assert r1.is_affected is True
    assert r1.n_split == 1
    assert r1.n_not_found == 1
    assert r1.has_model_change is True

    assert r2.is_affected is False
    assert r2.has_model_change is True
    assert r2.n_new_in_tair12 == 1

    agg = summarize_resolved_lists([r1, r2], seed=20261130, n_boot=500)
    assert agg["per_list_affected_wilson"]["proportion"] == pytest.approx(0.5)
    assert agg["per_paper_affected_wilson"]["proportion"] == pytest.approx(0.5)
