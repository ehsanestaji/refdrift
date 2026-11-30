"""Validation checks: 50 random AGIs vs NCBI feature tables and 20 lists vs raw files."""

from __future__ import annotations

import csv
import gzip
import io
import json
import zipfile
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import xlrd
from docx import Document

from tair12audit.extract import AGI_REGEX
from tair12audit.history import AFFECTED_CLASSES, A0Map
from tair12audit.stats import clopper_pearson_ci


def parse_ncbi_feature_table_agis(path: Path) -> set[str]:
    """Independently extract active nuclear AGIs from an NCBI *_feature_table.txt.gz file."""
    agis: set[str] = set()
    organellar = {"NC_037304.1", "NC_000932.1", "BK010421.1", "AP000423.1", "MT", "Pltd"}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 17:
                continue
            feature_type = cols[0]
            seqid = cols[6]
            if seqid in organellar or feature_type not in {
                "gene",
                "pseudogene",
                "ncRNA",
                "mRNA",
                "tRNA",
                "rRNA",
                "misc_RNA",
                "precursor_RNA",
            }:
                continue
            locus_tag = cols[16].strip().removeprefix("TAIR12_TAIR12_").removeprefix("TAIR12_")
            m = AGI_REGEX.search(locus_tag)
            if m and m.group(1).upper() in {"1", "2", "3", "4", "5"}:
                agis.add(f"AT{m.group(1).upper()}G{m.group(2)}")
    return agis


def validate_50_random_agis(
    lists_tsv: Path,
    a0_map: A0Map,
    araport11_feature_table: Path,
    tair12_feature_table: Path,
    out_tsv: Path,
    n_sample: int = 50,
    seed: int = 20261130,
) -> dict[str, Any]:
    """Sample 50 distinct nuclear AGIs and cross-check against NCBI feature tables."""
    all_loci: set[str] = set()
    affected_pool: set[str] = set()
    with lists_tsv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            for agi in row["affected_loci"].split(","):
                if agi:
                    affected_pool.add(agi)
                    all_loci.add(agi)

    a11_ft = parse_ncbi_feature_table_agis(araport11_feature_table)
    t12_ft = parse_ncbi_feature_table_agis(tair12_feature_table)

    rng = np.random.default_rng(seed)
    affected_sorted = sorted(affected_pool)
    retained_sorted = sorted(
        agi for agi, st in a0_map.araport11_statuses.items() if st.status not in AFFECTED_CLASSES
    )

    n_aff = min(25, len(affected_sorted))
    n_ret = n_sample - n_aff
    chosen_aff = [
        affected_sorted[int(i)] for i in rng.choice(len(affected_sorted), size=n_aff, replace=False)
    ]
    chosen_ret = [
        retained_sorted[int(i)] for i in rng.choice(len(retained_sorted), size=n_ret, replace=False)
    ]
    sampled = sorted(chosen_aff + chosen_ret)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    agreements = 0
    rows_out: list[dict[str, Any]] = []
    for agi in sampled:
        st = a0_map.classify(agi)
        pred_active_t12 = st.status in {"unchanged", "model_changed", "new_in_tair12"}
        pred_in_a11 = st.status in {
            "unchanged",
            "model_changed",
            "retired",
            "split",
            "merged",
            "reassigned",
        }

        obs_in_a11 = agi in a11_ft
        obs_active_t12 = agi in t12_ft
        agree = (pred_in_a11 == obs_in_a11) and (pred_active_t12 == obs_active_t12)
        if agree:
            agreements += 1
        rows_out.append(
            {
                "agi": agi,
                "a0_status": st.status,
                "pred_in_araport11": pred_in_a11,
                "ft_in_araport11": obs_in_a11,
                "pred_active_in_tair12": pred_active_t12,
                "ft_active_in_tair12": obs_active_t12,
                "independent_oracle_agree": agree,
                "tair_locus_url": f"https://www.arabidopsis.org/locus?name={agi}",
            }
        )

    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows_out)

    ci = clopper_pearson_ci(agreements, len(sampled))
    return {
        "n_checked": len(sampled),
        "n_affected_stratum": n_aff,
        "n_retained_stratum": n_ret,
        "agreements": agreements,
        "clopper_pearson_95ci": asdict(ci),
        "note": (
            "Cross-checked independently against NCBI RefSeq/INSDC *_feature_table.txt.gz exports; "
            "direct arabidopsis.org locus URLs exported in handcheck_50_agis.tsv (HTTP 403 to CLI)."
        ),
    }


def _independent_raw_column_agis(
    raw_supplements_dir: Path, source_file: str, sheet_or_table: str, col_idx: int
) -> tuple[int, list[str], str]:
    """Independently open raw archive/file and inspect target column without using extract.py."""
    parts = source_file.split("::")
    cur_bytes = (raw_supplements_dir / parts[0]).read_bytes()
    for inner in parts[1:]:
        if inner.lower().endswith(".gz") and not zipfile.is_zipfile(io.BytesIO(cur_bytes)):
            cur_bytes = gzip.decompress(cur_bytes)
        else:
            with zipfile.ZipFile(io.BytesIO(cur_bytes)) as zf:
                cur_bytes = zf.read(inner)
            if inner.lower().endswith(".gz"):
                cur_bytes = gzip.decompress(cur_bytes)

    leaf = parts[-1].lower().removesuffix(".gz")
    col_cells: list[str] = []
    if leaf.endswith(".xlsx"):
        wb = openpyxl.load_workbook(io.BytesIO(cur_bytes), read_only=True, data_only=True)
        try:
            ws = wb[sheet_or_table]
            empty_run = 0
            for row in ws.iter_rows(values_only=True):
                if all(v is None or v == "" for v in row):
                    empty_run += 1
                    if empty_run >= 250:
                        break
                    continue
                empty_run = 0
                val = row[col_idx] if col_idx < len(row) else None
                col_cells.append("" if val is None else str(val).strip())
        finally:
            wb.close()
    elif leaf.endswith(".xls"):
        book = xlrd.open_workbook(file_contents=cur_bytes)
        sh = book.sheet_by_name(sheet_or_table)
        for r in range(sh.nrows):
            if col_idx < sh.ncols and sh.cell_type(r, col_idx) not in (
                xlrd.XL_CELL_EMPTY,
                xlrd.XL_CELL_BLANK,
                xlrd.XL_CELL_DATE,
            ):
                col_cells.append(str(sh.cell_value(r, col_idx)).strip())
    elif leaf.endswith(".docx"):
        doc = Document(io.BytesIO(cur_bytes))
        t_idx = int(sheet_or_table.removeprefix("docx_table_"))
        tbl = doc.tables[t_idx]
        for row in tbl.rows:
            dedup_vals: list[str] = []
            seen: set[int] = set()
            for c in row.cells:
                if id(c._tc) in seen:
                    dedup_vals.append("")
                else:
                    seen.add(id(c._tc))
                    dedup_vals.append(c.text.strip())
            if col_idx < len(dedup_vals):
                col_cells.append(dedup_vals[col_idx])
    elif leaf.endswith((".csv", ".tsv", ".txt", ".gz")):
        raw_txt = (
            gzip.decompress(cur_bytes).decode("utf-8", errors="replace")
            if leaf.endswith(".gz")
            else cur_bytes.decode("utf-8", errors="replace")
        )
        lines = raw_txt.splitlines()
        sample = "\n".join(lines[:25])
        delim = "\t" if leaf.endswith(".tsv") or sample.count("\t") >= sample.count(",") else ","
        try:
            delim = csv.Sniffer().sniff(sample, delimiters="\t,;|").delimiter
        except csv.Error:
            pass
        for row in csv.reader(io.StringIO(raw_txt), delimiter=delim):
            if col_idx < len(row) and row[col_idx].strip():
                col_cells.append(row[col_idx].strip())

    nuclear: dict[str, None] = {}
    first_text = ""
    saw_agi = False
    for c in col_cells:
        if not c:
            continue
        matches = list(AGI_REGEX.finditer(c))
        if not matches:
            if not saw_agi and len(c) <= 120:
                first_text = c
            continue
        saw_agi = True
        for m in matches:
            ch = m.group(1).upper()
            if ch in {"1", "2", "3", "4", "5"}:
                nuclear[f"AT{ch}G{m.group(2)}"] = None
    return len(col_cells), list(nuclear.keys()), first_text


def validate_20_parsed_lists(
    lists_tsv: Path,
    raw_supplements_dir: Path,
    out_tsv: Path,
    n_sample: int = 20,
    seed: int = 20261130,
) -> dict[str, Any]:
    """Independently re-open and verify 20 sampled parsed lists against source files."""
    with lists_tsv.open("r", encoding="utf-8") as fh:
        all_rows = list(csv.DictReader(fh, delimiter="\t"))

    rng = np.random.default_rng(seed)
    k = min(n_sample, len(all_rows))
    idxs = sorted(int(i) for i in rng.choice(len(all_rows), size=k, replace=False))

    agreements = 0
    audit_rows: list[dict[str, Any]] = []
    for i in idxs:
        r = all_rows[i]
        n_cells, raw_loci, raw_hdr = _independent_raw_column_agis(
            raw_supplements_dir,
            r["source_file"],
            r["sheet_or_table"],
            int(r["column_index"]),
        )
        expected_n = int(r["n_nuclear"])
        exact_match = len(raw_loci) == expected_n
        if exact_match:
            agreements += 1
        audit_rows.append(
            {
                "pmcid": r["pmcid"],
                "pub_year": r["pub_year"],
                "source_file": r["source_file"],
                "sheet_or_table": r["sheet_or_table"],
                "column_index": r["column_index"],
                "parsed_header": r["column_header"].replace("\n", " "),
                "raw_header": raw_hdr.replace("\n", " "),
                "raw_nonempty_cells": n_cells,
                "parsed_n_nuclear": expected_n,
                "raw_verified_n_nuclear": len(raw_loci),
                "first_3_agis": ",".join(raw_loci[:3]),
                "last_3_agis": ",".join(raw_loci[-3:]),
                "exact_count_match": exact_match,
            }
        )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)

    ci = clopper_pearson_ci(agreements, k)
    return {
        "n_lists_checked": k,
        "agreements": agreements,
        "clopper_pearson_95ci": asdict(ci),
    }


def save_validation_summary(payload: dict[str, Any], path: Path) -> None:
    """Write JSON summary of validation checks."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
