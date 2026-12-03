from pathlib import Path

from tair12audit.history import A0Map, LocusStatus
from tair12audit.vignettes_attrition import (
    build_legacy_absent_agi_table,
    classify_legacy_unmatched_agis,
    classify_supplement_attrition,
)


def test_classify_legacy_unmatched_agis() -> None:
    a0 = A0Map(
        araport11_statuses={
            "AT1G01010": LocusStatus("AT1G01010", "unchanged", "protein_coding", "protein_coding")
        },
        new_in_tair12={},
        historical_extra={},
        has_direct_locushistory=False,
    )
    members = [
        {"nuclear_agis": ["AT1G01010", "AT4G22753", "AT2G99990", "AT5G00001"]},
        {"nuclear_agis": ["AT4G22753"]},
    ]
    res = classify_legacy_unmatched_agis(
        members,
        a0,
        tair10_2010_agis={"AT4G22753"},
        db_legacy_agis={"AT2G99990"},
    )
    assert res["total_absent_entries"] == 4
    assert res["total_absent_distinct_agis"] == 3
    assert res["verified_legacy_pre_araport11_entries"] == 3
    assert res["entries_by_origin"]["unmatched_nonexistent_or_typo"] == 1


def test_build_legacy_absent_agi_table() -> None:
    rows = build_legacy_absent_agi_table(
        known_agis={"AT1G01010"},
        tair10_2010_agis={"AT1G01010", "AT4G22753", "AT2G99990"},
        db_legacy_agis={"AT2G99990", "AT3G00001", "AT1G01010"},
    )
    assert rows == [
        ("AT2G99990", "retired_in_araport11_from_tair10"),
        ("AT3G00001", "pre_tair10_legacy_in_databases"),
        ("AT4G22753", "retired_in_araport11_from_tair10"),
    ]


def test_classify_supplement_attrition(tmp_path: Path) -> None:
    (tmp_path / "PMC2_tab.csv").write_text("col1,col2\nfoo,bar\n", encoding="utf-8")
    (tmp_path / "PMC3_sub.csv").write_text("gene\nAT1G01010\nAT1G01020\n", encoding="utf-8")
    attempted = [
        {"pmcid": "PMC1", "outcome": "no_gene_list"},
        {"pmcid": "PMC2", "outcome": "no_gene_list"},
        {"pmcid": "PMC3", "outcome": "no_gene_list"},
        {"pmcid": "PMC4", "outcome": "qualifying_lists"},
    ]
    att = classify_supplement_attrition(attempted, tmp_path)
    assert att["non_qualifying_downloaded_total"] == 3
    assert att["breakdown"]["pdf_or_media_only_no_tabular"] == 1
    assert att["breakdown"]["tabular_with_zero_nuclear_agis"] == 1
    assert att["breakdown"]["tabular_with_1_to_9_nuclear_agis"] == 1
