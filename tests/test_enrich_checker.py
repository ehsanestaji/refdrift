"""Offline unit tests for Arm A4 GO mapping/Gaf parsing and `tair12audit check` CLI."""

from __future__ import annotations

import gzip
from pathlib import Path

from tair12audit.chain import paf_line_to_chain_record, write_chain_variants
from tair12audit.checker import run_check_command
from tair12audit.enrich import load_arabidopsis_gaf_associations, map_agis_to_tair12
from tair12audit.history import build_a0_map
from tests.test_history_resolve import ARAPORT11_FIXTURE, LOCUSHISTORY_FIXTURE, TAIR12_FIXTURE


def test_map_agis_to_tair12_primary_and_drop_splits(tmp_path: Path) -> None:
    a11 = tmp_path / "a11.gff3"
    t12 = tmp_path / "t12.gff3"
    lh = tmp_path / "lh.txt"
    a11.write_text(ARAPORT11_FIXTURE, encoding="utf-8")
    t12.write_text(TAIR12_FIXTURE, encoding="utf-8")
    lh.write_text(LOCUSHISTORY_FIXTURE, encoding="utf-8")
    a0 = build_a0_map(a11, t12, lh)

    # AT1G01010: unchanged, AT1G01020: model_changed, AT1G01030: retired,
    # AT1G01040: split -> AT1G99001 + AT1G99002, AT1G01050: merged -> AT1G01010
    study = ["At1g01020.1", "AT1G01030", "AT1G01040", "AT1G01050"]
    mapped_prim = map_agis_to_tair12(study, a0, drop_splits=False)
    assert mapped_prim == {"AT1G01010", "AT1G01020", "AT1G99001", "AT1G99002"}

    mapped_drop = map_agis_to_tair12(study, a0, drop_splits=True)
    assert mapped_drop == {"AT1G01010", "AT1G01020"}


def test_load_arabidopsis_gaf_skips_not_qualifiers(tmp_path: Path) -> None:
    gaf_gz = tmp_path / "mini.gaf.gz"
    lines = [
        "!gaf-version: 2.2",
        "UniProtKB\tP00001\tSYM1\tenables\tGO:0003677\tPMID:1\tIDA\t\tF\tDesc\tSYM1|At1g01010\tprotein\ttaxon:3702\t20260101\tTAIR",
        "UniProtKB\tP00001\tSYM1\tNOT|enables\tGO:0005515\tPMID:2\tIDA\t\tF\tDesc\tSYM1|At1g01010\tprotein\ttaxon:3702\t20260101\tTAIR",
    ]
    with gzip.open(gaf_gz, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    assoc = load_arabidopsis_gaf_associations(gaf_gz)
    assert assoc == {"AT1G01010": {"GO:0003677"}}


def test_standalone_checker_gene_list_and_bed(tmp_path: Path) -> None:
    a11 = tmp_path / "a11.gff3"
    t12 = tmp_path / "t12.gff3"
    lh = tmp_path / "lh.txt"
    a11.write_text(ARAPORT11_FIXTURE, encoding="utf-8")
    t12.write_text(TAIR12_FIXTURE, encoding="utf-8")
    lh.write_text(LOCUSHISTORY_FIXTURE, encoding="utf-8")
    a0 = build_a0_map(a11, t12, lh)

    paf1 = "\t".join(
        [
            "1",
            "5000",
            "1100",
            "1300",
            "+",
            "1",
            "5000",
            "100",
            "300",
            "200",
            "200",
            "60",
            "cg:Z:200M",
        ]
    )
    rec = paf_line_to_chain_record(paf1, 1, min_alen=50)
    assert rec is not None
    chain_paths = write_chain_variants([rec], tmp_path / "chains")
    num_chain = Path(chain_paths["num"])

    gene_txt = tmp_path / "my_genes.tsv"
    gene_txt.write_text("gene_id\nAt1g01010.1\nAT1G01030\nATCG00020\n", encoding="utf-8")
    rep_genes = run_check_command(gene_txt, a0, num_chain)
    assert rep_genes["mode"] == "gene_list"
    assert rep_genes["distinct_nuclear_agis"] == 2
    assert rep_genes["distinct_organellar_agis"] == 1
    assert rep_genes["n_changed_in_tair12"] == 1

    bed_file = tmp_path / "peaks.bed"
    bed_file.write_text("Chr1\t120\t180\tpk1\t0\t+\nChr1\t10\t40\tpk2\t0\t+\n", encoding="utf-8")
    rep_bed = run_check_command(bed_file, a0, num_chain)
    assert rep_bed["mode"] == "bed_coordinates"
    assert rep_bed["unique_lifted"] == 1
    assert rep_bed["unlifted"] == 1
