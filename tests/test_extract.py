"""Offline fixture tests for AGI extraction across xlsx, xls, tsv, docx, zip, and gz."""

from __future__ import annotations

import gzip
import io
import zipfile
from unittest.mock import MagicMock, patch

import openpyxl
import xlrd
from docx import Document

from tair12audit.extract import (
    extract_agis_from_text,
    extract_lists_from_bytes,
    extract_lists_from_grid,
)


def test_mixed_case_and_model_suffixes() -> None:
    text = (
        "Genes: AT1G01010, At2g33430.1, at5g12345.12, ATCG00020, ATMG00010.2, NOT_AN_AGI AT9G00001"
    )
    hits = extract_agis_from_text(text)
    assert [(h.locus, h.isoform, h.is_nuclear) for h in hits] == [
        ("AT1G01010", None, True),
        ("AT2G33430", "1", True),
        ("AT5G12345", "12", True),
        ("ATCG00020", None, False),
        ("ATMG00010", "2", False),
    ]


def test_grid_threshold_and_organellar_exclusion() -> None:
    # Column 0: 9 distinct nuclear (with isoform duplicate) + 3 organellar -> below 10 threshold
    # Column 1: 10 distinct nuclear mixed-case -> qualifies
    rows = [["Short_col", "DEG_upregulated"]]
    for i in range(1, 10):
        rows.append([f"AT1G010{i:02d}.1", f"At3g020{i:02d}"])
    rows.append(["AT1G01001.2", "at4g99990.3"])
    rows.append(["ATCG00020", ""])
    rows.append(["ATMG00010", ""])

    lists = extract_lists_from_grid(rows, "supp.tsv", "Sheet1", min_nuclear_agis=10)
    assert len(lists) == 1
    lst = lists[0]
    assert lst.column_index == 1
    assert lst.column_header == "DEG_upregulated"
    assert lst.list_type == "DEG"
    assert len(lst.nuclear_loci) == 10
    assert "AT4G99990" in lst.nuclear_loci
    assert "AT4G99990.3" in lst.isoform_tokens


def test_xlsx_with_merged_cells() -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    assert ws is not None
    ws.title = "ChIP_targets"
    ws["A1"] = "Merged Banner Across Columns"
    ws.merge_cells("A1:B1")
    ws["A2"] = "Peak_Target_AGI"
    ws["B2"] = "Notes"
    for i in range(12):
        ws.cell(row=3 + i, column=1, value=f"At1g{10000 + i:05d}")
        ws.cell(row=3 + i, column=2, value="bound")

    buf = io.BytesIO()
    wb.save(buf)
    lists = extract_lists_from_bytes(buf.getvalue(), "table_s1.xlsx", min_nuclear_agis=10)
    assert len(lists) == 1
    assert lists[0].list_type == "ChIP_DAP"
    assert len(lists[0].nuclear_loci) == 12


def test_docx_merged_cells_not_duplicated_across_columns() -> None:
    doc = Document()
    table = doc.add_table(rows=12, cols=2)
    # Merge row 0 across both columns and put AGIs only in column 0 except row 1 merged
    hdr_a, hdr_b = table.row_cells(0)
    hdr_a.merge(hdr_b)
    hdr_a.text = "GWAS candidate genes"
    for r in range(1, 12):
        c0, c1 = table.row_cells(r)
        if r == 1:
            c0.merge(c1)
            c0.text = "AT2G01001"
        else:
            c0.text = f"at2g{1000 + r:05d}"
            c1.text = "1.2e-6"

    buf = io.BytesIO()
    doc.save(buf)
    lists = extract_lists_from_bytes(buf.getvalue(), "supp.docx", min_nuclear_agis=10)
    assert len(lists) == 1
    assert lists[0].column_index == 0
    assert lists[0].list_type == "GWAS_QTL"
    assert len(lists[0].nuclear_loci) == 11


def test_xls_date_cells_ignored_cleanly() -> None:
    fake_sheet = MagicMock()
    fake_sheet.nrows = 12
    fake_sheet.ncols = 2

    def cell_type(r: int, c: int) -> int:
        if r == 0:
            return xlrd.XL_CELL_TEXT
        if c == 1:
            return xlrd.XL_CELL_DATE
        return xlrd.XL_CELL_TEXT

    def cell_value(r: int, c: int) -> str | float:
        if r == 0:
            return "Locus" if c == 0 else "SEPT9_date"
        if c == 1:
            return 44813.0  # Excel serial date
        return f"AT5G{20000 + r:05d}.1"

    fake_sheet.cell_type.side_effect = cell_type
    fake_sheet.cell_value.side_effect = cell_value

    fake_book = MagicMock()
    fake_book.sheet_names.return_value = ["LegacyXLS"]
    fake_book.sheet_by_name.return_value = fake_sheet

    with patch("tair12audit.extract.xlrd.open_workbook", return_value=fake_book):
        lists = extract_lists_from_bytes(b"fake-xls-bytes", "legacy_2012.xls", min_nuclear_agis=10)
    assert len(lists) == 1
    assert len(lists[0].nuclear_loci) == 11


def test_zip_and_gzip_containers() -> None:
    tsv_lines = ["GeneID\tLogFC"] + [f"AT3G{30000 + i:05d}\t2.1" for i in range(10)]
    tsv_bytes = ("\n".join(tsv_lines)).encode("utf-8")
    gz_bytes = gzip.compress(tsv_bytes)

    inner_zip = io.BytesIO()
    with zipfile.ZipFile(inner_zip, "w") as izf:
        izf.writestr("Supp_DEGs.tsv.gz", gz_bytes)

    zbuf = io.BytesIO()
    with zipfile.ZipFile(zbuf, "w") as zf:
        zf.writestr("publisher-s001.zip", inner_zip.getvalue())
        zf.writestr("__MACOSX/._Supp_DEGs.tsv.gz", b"junk")

    lists = extract_lists_from_bytes(zbuf.getvalue(), "all_supplements.zip", min_nuclear_agis=10)
    assert len(lists) == 1
    assert lists[0].list_type == "DEG"
    assert len(lists[0].nuclear_loci) == 10
