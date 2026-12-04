"""Offline unit tests for multi-omics biotype, antisense overlap, and boundary shift metrics."""

from __future__ import annotations

from pathlib import Path

import pytest

from tair12audit.liftcheck import ChainIndex
from tair12audit.multiomics import (
    MOVED_GENES_TSV,
    TAIR12_GFF,
    GranularGene,
    _recommended_action,
    compute_boundary_shifts,
    count_antisense_overlaps,
    insdc_symbol_repairs,
    load_moved_gene_agis,
    opposite_strand_partners,
    parse_granular_nuclear_genes,
    repair_insdc_symbol,
    summarize_granular_biotypes,
    tair12_insdc_symbol_repairs,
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


def test_symbols_skip_tair12_placeholders_and_read_synonyms(tmp_path: Path) -> None:
    gff11 = tmp_path / "a11.gff"
    gff11.write_text(
        "NC_003070.9\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-AT1G01010;locus_tag=AT1G01010;"
        "Name=NAC001;gene=NAC001;gene_biotype=protein_coding;"
        "gene_synonym=ANAC001,NAC domain containing protein 1,T25K16.1,AT1G01010\n"
        "NC_003070.9\tRefSeq\tgene\t900\t1200\t.\t+\t.\tID=gene-AT1G01130;locus_tag=AT1G01130;"
        "Name=AT1G01130;gene_biotype=protein_coding;gene_synonym=F6F3.33%2Cx\n",
        encoding="utf-8",
    )
    gff12 = tmp_path / "t12.gff"
    gff12.write_text(
        "OZ408683.1\tEMBL\tgene\t120\t520\t.\t+\t.\tID=gene-TAIR12_TAIR12_AT1G01010;"
        "Name=NAC001;gene=NAC001;gene_biotype=protein_coding;locus_tag=TAIR12_TAIR12_AT1G01010\n"
        "OZ408683.1\tEMBL\tgene\t920\t1220\t.\t+\t.\tID=gene-TAIR12_TAIR12_AT1G01130;"
        "Name=TAIR12_TAIR12_AT1G01130;gene_biotype=protein_coding;"
        "locus_tag=TAIR12_TAIR12_AT1G01130\n",
        encoding="utf-8",
    )
    g11 = parse_granular_nuclear_genes(gff11)
    g12 = parse_granular_nuclear_genes(gff12)
    assert g12["AT1G01130"].symbol == ""
    assert g12["AT1G01010"].symbol == "NAC001"
    assert g11["AT1G01130"].symbol == ""
    assert g11["AT1G01010"].synonyms == ("ANAC001", "NAC domain containing protein 1", "T25K16.1")
    assert g11["AT1G01130"].synonyms == ("F6F3.33,x",)


@pytest.mark.parametrize(
    ("raw", "repaired"),
    [
        ("ARA 1.00", "ARA1"),
        ("MTP 10.00", "MTP10"),
        ("-ARA 2.00", "ARA-2"),
        ("-PEN 2.00", "PEN-2"),
        # left alone: real decimal names, spaced integers, ordinary names
        ("GLR3.4", "GLR3.4"),
        ("HSP17.8", "HSP17.8"),
        ("ACD26.0", "ACD26.0"),
        ("ATHSP22.0", "ATHSP22.0"),
        ("HSP22.0", "HSP22.0"),
        ("ESL3.05", "ESL3.05"),
        ("IQD 18", "IQD 18"),
        ("PEARLI 4", "PEARLI 4"),
        ("NAC001", "NAC001"),
        ("", ""),
    ],
)
def test_repair_insdc_symbol(raw: str, repaired: str) -> None:
    assert repair_insdc_symbol(raw) == repaired


def test_parse_repairs_dot00_symbols_and_keeps_the_insdc_text(tmp_path: Path) -> None:
    lines = [
        ("AT4G16130", "ARA 1.00"),
        ("AT1G06400", "-ARA 2.00"),
        ("AT1G05200", "GLR3.4"),
        ("AT1G01010", "IQD 18"),
    ]
    gff12 = tmp_path / "t12.gff"
    gff12.write_text(
        "".join(
            f"OZ408683.1\tEMBL\tgene\t{100 * i + 1}\t{100 * i + 50}\t.\t+\t.\t"
            f"ID=gene-TAIR12_TAIR12_{agi};Name={sym};gene={sym};gene_biotype=protein_coding;"
            f"locus_tag=TAIR12_TAIR12_{agi}\n"
            for i, (agi, sym) in enumerate(lines, 1)
        ),
        encoding="utf-8",
    )
    g12 = parse_granular_nuclear_genes(gff12)
    assert {a: g.symbol for a, g in g12.items()} == {
        "AT4G16130": "ARA1",
        "AT1G06400": "ARA-2",
        "AT1G05200": "GLR3.4",
        "AT1G01010": "IQD 18",
    }
    assert insdc_symbol_repairs(g12) == {"AT1G06400": "-ARA 2.00", "AT4G16130": "ARA 1.00"}


def test_tair12_has_exactly_235_dot00_symbols() -> None:
    repo = Path(__file__).resolve().parents[1]
    if not (repo / TAIR12_GFF).exists():
        pytest.skip("TAIR12 GFF3 is not downloaded")
    repairs = tair12_insdc_symbol_repairs(repo)
    assert len(repairs) == 235
    assert repairs["AT4G16130"] == "ARA 1.00"
    assert {a: r for a, r in repairs.items() if r.startswith("-")} == {
        "AT1G06400": "-ARA 2.00",
        "AT5G09310": "-PEN 2.00",
    }


def test_signed_boundary_shifts_follow_transcript_direction(tmp_path: Path) -> None:
    chain_p = tmp_path / "toy.chain"
    chain_p.write_text(
        "chain 1000 1 10000 + 0 10000 1 10000 + 0 10000 1\n10000\n\n", encoding="utf-8"
    )
    chain = ChainIndex(chain_p)
    g11 = {
        "AT1G00010": GranularGene("AT1G00010", "", "protein_coding", "1", 100, 500, "+"),
        "AT1G00020": GranularGene("AT1G00020", "", "protein_coding", "1", 600, 900, "-"),
        "AT1G00030": GranularGene("AT1G00030", "", "lncRNA", "1", 2000, 2300, "+"),
    }
    g12 = {
        # 5' end 20 bp downstream (shortened), 3' end 20 bp downstream (extended)
        "AT1G00010": GranularGene("AT1G00010", "", "protein_coding", "1", 120, 520, "+"),
        # minus strand: TSS 900 -> 880 is downstream (+20); TES 600 -> 650 is upstream (-50)
        "AT1G00020": GranularGene("AT1G00020", "", "protein_coding", "1", 650, 880, "-"),
        "AT1G00030": GranularGene("AT1G00030", "", "lncRNA", "1", 1990, 2300, "+"),
    }
    summary, per_locus = compute_boundary_shifts(g11, g12, chain)
    assert per_locus["AT1G00010"] == (20, 20)
    assert per_locus["AT1G00020"] == (20, -50)
    assert per_locus["AT1G00030"] == (-10, 0)
    # paper statistics stay restricted to loci coding in both releases
    assert summary["lifted_retained_coding_genes"] == 2
    assert summary["tes_shifted_ge_50bp"]["successes"] == 1


def test_opposite_strand_partners_per_locus() -> None:
    genes = {
        "AT1G00010": GranularGene("AT1G00010", "", "protein_coding", "1", 100, 500, "+"),
        "AT1G00015": GranularGene("AT1G00015", "", "antisense_RNA", "1", 450, 700, "-"),
        "AT1G00020": GranularGene("AT1G00020", "", "protein_coding", "1", 800, 900, "-"),
    }
    partners = opposite_strand_partners(genes)
    assert partners["AT1G00010"] == ("AT1G00015",)
    assert partners["AT1G00015"] == ("AT1G00010",)
    assert partners["AT1G00020"] == ()
    ov = count_antisense_overlaps(genes)
    assert ov["overlapped_by_opposite_strand_gene"]["successes"] == 1
    assert ov["overlapped_by_opposite_strand_noncoding"]["successes"] == 1


def test_moved_gene_list_and_action(tmp_path: Path) -> None:
    repo = Path(__file__).resolve().parents[1]
    moved = load_moved_gene_agis(repo / MOVED_GENES_TSV)
    swaps = {a: m.adopted_model_of for a, m in moved.items() if m.kind == "neighbour_swap"}
    assert swaps == {"AT1G19715": "AT1G19720", "AT1G29179": "AT1G29180", "AT5G05420": "AT5G05430"}
    assert sum(m.kind == "relocated_to_other_copy" for m in moved.values()) == 67
    assert moved["AT1G24793"].sequence_vs_araport11 == "identical"  # LpxC1

    act = _recommended_action("model_changed", "all_proteins_altered", "", "", moved["AT1G29179"])
    assert act.startswith("AGI now names a different gene") and "AT1G29180" in act
    act = _recommended_action(
        "model_changed", "identical_isoform_proteome", "", "", moved["AT1G34850"]
    )
    assert act.startswith("AGI now names a different gene copy (TAIR: sequence identical)")
    assert "now AT1G34930" in act
    act = _recommended_action("unchanged", "", "", "", moved["AT1G24793"])
    assert "TAIR12 has no gene at the Araport11 position" in act
    assert _recommended_action("model_changed", "identical_isoform_proteome", "").startswith(
        "Keep AGI"
    )

    bad = tmp_path / "moved.tsv"
    bad.write_text("agi\tkind\tadopted_model_of\tsource\nAT1G01010\tmoved\t\tx\n", "utf-8")
    with pytest.raises(ValueError, match="unknown kind"):
        load_moved_gene_agis(bad)


def test_moved_gene_list_matches_tair_file() -> None:
    """The committed list must equal TAIR12_name_moved_loci.tsv whenever that file is present."""
    import csv
    import hashlib

    import yaml

    repo = Path(__file__).resolve().parents[1]
    entry = yaml.safe_load((repo / "config/sources.yaml").read_text(encoding="utf-8"))["sources"][
        "tair12_name_moved_loci"
    ]
    raw = repo / entry["local_path"]
    if not raw.exists():
        pytest.skip("TAIR12_name_moved_loci.tsv is not downloaded (TAIR gates scripted access)")
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == entry["expected_sha256"]
    with raw.open(encoding="utf-8") as fh:
        tair = {
            r["AGI"]: (
                r["TAIR12_gene_at_original_copy"].replace("none", ""),
                r["TAIR12_sequence_vs_Araport11"],
            )
            for r in csv.DictReader(fh, delimiter="\t")
        }
    moved = load_moved_gene_agis(repo / MOVED_GENES_TSV)
    ours = {
        a: (m.gene_at_original_copy, m.sequence_vs_araport11)
        for a, m in moved.items()
        if m.kind == "relocated_to_other_copy"
    }
    assert ours == tair
