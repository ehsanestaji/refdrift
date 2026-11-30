"""Offline unit tests for Arm A3 public database auditors and validation helpers."""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from tair12audit.databases import classify_agi_set
from tair12audit.history import build_a0_map
from tair12audit.validate import parse_ncbi_feature_table_agis
from tests.test_history_resolve import ARAPORT11_FIXTURE, LOCUSHISTORY_FIXTURE, TAIR12_FIXTURE


def test_classify_agi_set_database_era(tmp_path: Path) -> None:
    a11 = tmp_path / "a11.gff3"
    t12 = tmp_path / "t12.gff3"
    lh = tmp_path / "lh.txt"
    a11.write_text(ARAPORT11_FIXTURE, encoding="utf-8")
    t12.write_text(TAIR12_FIXTURE, encoding="utf-8")
    lh.write_text(LOCUSHISTORY_FIXTURE, encoding="utf-8")
    a0 = build_a0_map(a11, t12, lh)

    res = classify_agi_set(
        "Ensembl Plants (fixture)",
        "release-63",
        {"AT1G01010", "AT1G01020", "AT1G01030", "AT1G01040", "ATMG00010"},
        a0,
        snapshot_date="2026-11-30",
    )
    assert res.total_nuclear_agis == 4
    assert res.n_retired == 1
    assert res.n_split == 1
    assert res.n_stale_pre_tair12 == 2
    assert res.stale_wilson_95ci["proportion"] == pytest.approx(0.5)


def test_parse_ncbi_feature_table_agis(tmp_path: Path) -> None:
    ft_path = tmp_path / "ft.txt.gz"
    hdr = "\t".join(["# feature"] + [f"c{i}" for i in range(1, 16)] + ["locus_tag"])
    r1 = "\t".join(
        ["gene", "protein_coding", "GCA", "P", "chr", "1", "OZ408683.1"]
        + [""] * 9
        + ["TAIR12_TAIR12_AT1G01010"]
    )
    r2 = "\t".join(
        ["gene", "protein_coding", "GCF", "N", "mt", "MT", "NC_037304.1"] + [""] * 9 + ["ATMG00010"]
    )
    with gzip.open(ft_path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join([hdr, r1, r2]) + "\n")
    agis = parse_ncbi_feature_table_agis(ft_path)
    assert agis == {"AT1G01010"}
