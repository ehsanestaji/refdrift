"""AGI extraction and column-wise supplementary gene-list parser."""

from __future__ import annotations

import csv
import gzip
import io
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path

import openpyxl
import xlrd
from docx import Document

AGI_REGEX = re.compile(r"\bAT([1-5CM])G(\d{5})(?:\.(\d+))?\b", re.IGNORECASE)
TAIR12_FOUR_DIGIT_REGEX = re.compile(r"\b(AT1G3408|AT1G3695|AT3G4412)(?:\.(\d+))?\b", re.IGNORECASE)
TAIR12_RRNA_REGEX = re.compile(r"\b(AT[1-5]R\d{6})\b", re.IGNORECASE)

SUPPORTED_EXTENSIONS = {".xlsx", ".xls", ".csv", ".tsv", ".txt", ".docx"}

_DEG_KEYS = (
    "deg",
    "differentially expressed",
    "up-regulated",
    "down-regulated",
    "upregulated",
    "downregulated",
    "rna-seq",
    "transcriptom",
    "log2fc",
    "fold change",
)
_CLUSTER_KEYS = ("go ", "gene ontology", "pathway", "kegg", "enrichment", "module", "cluster")


@dataclass(frozen=True)
class AgiHit:
    """Single parsed AGI token."""

    locus: str
    chromosome: str
    isoform: str | None
    is_nuclear: bool


_PROSE_HEADER_KEYS = (
    "description",
    "annotation",
    "symbols:",
    "defline",
    "definition",
    "function",
    "product",
)


@dataclass(frozen=True)
class ExtractedGeneList:
    """One qualifying column-level gene list (>= min_nuclear_agis distinct nuclear AGIs)."""

    source_file: str
    sheet_or_table: str
    column_index: int
    column_header: str
    list_type: str
    nuclear_loci: tuple[str, ...]
    organellar_loci: tuple[str, ...]
    isoform_tokens: tuple[str, ...]
    total_agi_mentions: int
    agi_row_fraction: float = 1.0
    is_primary_id_column: bool = True


def extract_agis_from_text(text: str) -> list[AgiHit]:
    """Extract standard 5-digit AGI mentions case-insensitively from text."""
    hits: list[AgiHit] = []
    for match in AGI_REGEX.finditer(text):
        chrom = match.group(1).upper()
        digits = match.group(2)
        isoform = match.group(3)
        locus = f"AT{chrom}G{digits}"
        hits.append(
            AgiHit(
                locus=locus,
                chromosome=chrom,
                isoform=isoform,
                is_nuclear=chrom in {"1", "2", "3", "4", "5"},
            )
        )
    return hits


def classify_list_header(header: str, sheet_name: str = "", source_file: str = "") -> str:
    """Classify list functional type from column header, sheet title, and filename."""
    combined = f"{header} {sheet_name} {source_file}".lower()
    if any(k in combined for k in _DEG_KEYS):
        return "DEG"
    if any(k in combined for k in ("gwas", "snp", "qtl", "association", "candidate")):
        return "GWAS_QTL"
    if any(k in combined for k in ("chip", "dap-seq", "peak", "binding", "target")):
        return "ChIP_DAP"
    if any(k in combined for k in ("proteom", "peptide", "mass spec", "phospho")):
        return "proteomics"
    if any(k in combined for k in _CLUSTER_KEYS):
        return "cluster_pathway"
    return "unspecified"


def extract_lists_from_grid(
    rows: list[list[str]],
    source_file: str,
    sheet_or_table: str,
    min_nuclear_agis: int = 10,
) -> list[ExtractedGeneList]:
    """Extract qualifying gene lists column by column from a 2D string grid."""
    if not rows:
        return []
    max_cols = max((len(r) for r in rows), default=0)
    extracted: list[ExtractedGeneList] = []

    for col_idx in range(max_cols):
        nuclear_seen: dict[str, None] = {}
        organellar_seen: dict[str, None] = {}
        isoform_seen: dict[str, None] = {}
        total_mentions = 0
        non_empty_data_rows = 0
        agi_rows = 0
        header_candidate = ""
        found_first_agi = False

        for row in rows:
            cell = row[col_idx].strip() if col_idx < len(row) and row[col_idx] else ""
            if not cell:
                continue
            hits = extract_agis_from_text(cell)
            if not hits:
                if not found_first_agi and len(cell) <= 120:
                    header_candidate = cell
                elif found_first_agi:
                    non_empty_data_rows += 1
                continue
            found_first_agi = True
            non_empty_data_rows += 1
            agi_rows += 1
            for hit in hits:
                total_mentions += 1
                if hit.is_nuclear:
                    nuclear_seen[hit.locus] = None
                    if hit.isoform is not None:
                        isoform_seen[f"{hit.locus}.{hit.isoform}"] = None
                else:
                    organellar_seen[hit.locus] = None

        if len(nuclear_seen) >= min_nuclear_agis:
            agi_frac = agi_rows / max(non_empty_data_rows, 1)
            hdr_lower = header_candidate.lower()
            is_primary = agi_frac >= 0.5 and not any(k in hdr_lower for k in _PROSE_HEADER_KEYS)
            extracted.append(
                ExtractedGeneList(
                    source_file=source_file,
                    sheet_or_table=sheet_or_table,
                    column_index=col_idx,
                    column_header=header_candidate,
                    list_type=classify_list_header(header_candidate, sheet_or_table, source_file),
                    nuclear_loci=tuple(nuclear_seen.keys()),
                    organellar_loci=tuple(organellar_seen.keys()),
                    isoform_tokens=tuple(isoform_seen.keys()),
                    total_agi_mentions=total_mentions,
                    agi_row_fraction=round(agi_frac, 4),
                    is_primary_id_column=is_primary,
                )
            )
    return extracted


def _parse_xlsx_bytes(
    data: bytes,
    source_file: str,
    min_nuclear_agis: int,
) -> list[ExtractedGeneList]:
    wb = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    out: list[ExtractedGeneList] = []
    try:
        for sheet_name in wb.sheetnames:
            ws = wb[sheet_name]
            rows: list[list[str]] = []
            empty_streak = 0
            for row in ws.iter_rows(max_row=250_000, max_col=120, values_only=True):
                if all(v is None or v == "" for v in row):
                    empty_streak += 1
                    if empty_streak >= 250:
                        break
                    continue
                empty_streak = 0
                last_non_empty = 0
                for idx, v in enumerate(row):
                    if v is not None and v != "":
                        last_non_empty = idx + 1
                rows.append(["" if v is None else str(v) for v in row[:last_non_empty]])
            out.extend(extract_lists_from_grid(rows, source_file, sheet_name, min_nuclear_agis))
    finally:
        wb.close()
    return out


def _parse_xls_bytes(
    data: bytes,
    source_file: str,
    min_nuclear_agis: int,
) -> list[ExtractedGeneList]:
    book = xlrd.open_workbook(file_contents=data, on_demand=True)
    out: list[ExtractedGeneList] = []
    for sheet_name in book.sheet_names():
        sheet = book.sheet_by_name(sheet_name)
        rows: list[list[str]] = []
        for r_idx in range(sheet.nrows):
            row_vals: list[str] = []
            for c_idx in range(sheet.ncols):
                ctype = sheet.cell_type(r_idx, c_idx)
                val = sheet.cell_value(r_idx, c_idx)
                if ctype in (xlrd.XL_CELL_EMPTY, xlrd.XL_CELL_BLANK, xlrd.XL_CELL_DATE):
                    row_vals.append("")
                else:
                    row_vals.append(str(val))
            rows.append(row_vals)
        out.extend(extract_lists_from_grid(rows, source_file, sheet_name, min_nuclear_agis))
    return out


def _parse_delimited_bytes(
    data: bytes,
    source_file: str,
    ext: str,
    min_nuclear_agis: int,
) -> list[ExtractedGeneList]:
    text = data.decode("utf-8", errors="replace")
    if not AGI_REGEX.search(text):
        return []
    lines = text.splitlines()
    if not lines:
        return []
    sample = "\n".join(lines[:25])
    delimiter = "\t" if ext == ".tsv" else ","
    if ext == ".txt":
        delimiter = "\t" if sample.count("\t") >= sample.count(",") else ","
    try:
        sniffed = csv.Sniffer().sniff(sample, delimiters="\t,;|")
        delimiter = sniffed.delimiter
    except csv.Error:
        pass
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    rows = [list(r) for r in reader]
    return extract_lists_from_grid(rows, source_file, "table_0", min_nuclear_agis)


def _parse_docx_bytes(
    data: bytes,
    source_file: str,
    min_nuclear_agis: int,
) -> list[ExtractedGeneList]:
    doc = Document(io.BytesIO(data))
    out: list[ExtractedGeneList] = []
    for idx, table in enumerate(doc.tables):
        rows: list[list[str]] = []
        for row in table.rows:
            seen_tc: set[int] = set()
            row_vals: list[str] = []
            for cell in row.cells:
                tc_id = id(cell._tc)
                if tc_id in seen_tc:
                    row_vals.append("")
                else:
                    seen_tc.add(tc_id)
                    row_vals.append(cell.text.strip())
            rows.append(row_vals)
        table_name = f"docx_table_{idx}"
        out.extend(extract_lists_from_grid(rows, source_file, table_name, min_nuclear_agis))
    return out


def extract_lists_from_bytes(
    data: bytes,
    filename: str,
    min_nuclear_agis: int = 10,
    _depth: int = 0,
) -> list[ExtractedGeneList]:
    """Dispatch supplementary file bytes (including nested .gz and .zip) to column parsers."""
    if _depth > 3:
        return []
    lower = filename.lower()
    if lower.endswith(".gz"):
        inner_name = filename[:-3]
        return extract_lists_from_bytes(
            gzip.decompress(data),
            inner_name,
            min_nuclear_agis,
            _depth + 1,
        )

    if lower.endswith(".zip"):
        out: list[ExtractedGeneList] = []
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            for info in zf.infolist():
                base = Path(info.filename).name
                if info.is_dir() or "/__MACOSX/" in info.filename or base.startswith("._"):
                    continue
                inner_ext = Path(info.filename).suffix.lower()
                if inner_ext in SUPPORTED_EXTENSIONS or inner_ext in {".gz", ".zip"}:
                    if info.file_size > 60_000_000:
                        continue
                    try:
                        out.extend(
                            extract_lists_from_bytes(
                                zf.read(info.filename),
                                f"{filename}::{info.filename}",
                                min_nuclear_agis,
                                _depth + 1,
                            )
                        )
                    except Exception:
                        continue
        return out

    ext = Path(lower).suffix
    if ext == ".xlsx":
        return _parse_xlsx_bytes(data, filename, min_nuclear_agis)
    if ext == ".xls":
        return _parse_xls_bytes(data, filename, min_nuclear_agis)
    if ext in {".csv", ".tsv", ".txt"}:
        return _parse_delimited_bytes(data, filename, ext, min_nuclear_agis)
    if ext == ".docx":
        return _parse_docx_bytes(data, filename, min_nuclear_agis)
    return []


def extract_lists_from_path(path: Path, min_nuclear_agis: int = 10) -> list[ExtractedGeneList]:
    """Extract qualifying gene lists from a file on disk."""
    return extract_lists_from_bytes(path.read_bytes(), path.name, min_nuclear_agis=min_nuclear_agis)
