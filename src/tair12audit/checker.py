"""Standalone user-facing checker (`tair12audit check`) for gene lists and BED files."""

from __future__ import annotations

import gzip
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Any

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.extract import AGI_REGEX, extract_lists_from_bytes
from tair12audit.history import AFFECTED_CLASSES, A0Map
from tair12audit.liftcheck import ChainIndex


def check_gene_list_file(path: Path, a0_map: A0Map) -> dict[str, Any]:
    """Audit any spreadsheet, CSV/TSV, TXT, or DOCX file for stale pre-TAIR12 AGIs."""
    raw = path.read_bytes()
    lists = extract_lists_from_bytes(raw, path.name, min_nuclear_agis=1)
    nuclear_found: set[str] = set()
    organellar_found: set[str] = set()

    if lists:
        for gl in lists:
            nuclear_found.update(gl.nuclear_loci)
            organellar_found.update(gl.organellar_loci)
    else:
        text = (
            gzip.decompress(raw).decode("utf-8", errors="replace")
            if path.suffix.lower() == ".gz"
            else raw.decode("utf-8", errors="replace")
        )
        for m in AGI_REGEX.finditer(text):
            ch = m.group(1).upper()
            agi = f"AT{ch}G{m.group(2)}"
            if ch in {"1", "2", "3", "4", "5"}:
                nuclear_found.add(agi)
            else:
                organellar_found.add(agi)

    counts: Counter[str] = Counter()
    flagged: list[dict[str, Any]] = []
    for agi in sorted(nuclear_found):
        st = a0_map.classify(agi)
        counts[st.status] += 1
        if st.status in AFFECTED_CLASSES or st.status == "not_found":
            flagged.append(asdict(st))

    return {
        "input_file": str(path),
        "mode": "gene_list",
        "distinct_nuclear_agis": len(nuclear_found),
        "distinct_organellar_agis": len(organellar_found),
        "status_counts": dict(counts),
        "n_changed_in_tair12": sum(counts[c] for c in AFFECTED_CLASSES),
        "n_model_changed_in_tair12": counts["model_changed"],
        "flagged_identifiers": flagged,
    }


def check_bed_file(path: Path, chain_path: Path) -> dict[str, Any]:
    """Audit a TAIR10 BED/BED.GZ file for Col-CC.v2 liftover ambiguity and unlifted intervals."""
    idx = ChainIndex(chain_path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    counts: Counter[str] = Counter()
    flagged_intervals: list[dict[str, Any]] = []

    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line_no, line in enumerate(fh, start=1):
            s = line.strip()
            if not s or s.startswith(("#", "track", "browser")):
                continue
            cols = s.split()
            if len(cols) < 3:
                continue
            ch = normalize_nuclear_chrom(cols[0])
            if ch is None:
                counts["skipped_non_nuclear"] += 1
                continue
            s0, e0 = int(cols[1]), int(cols[2])
            strand = cols[5] if len(cols) >= 6 and cols[5] in {"+", "-"} else "+"
            st, tgt = idx.lift_interval(ch, s0, e0, strand)
            counts[st] += 1
            if st != "unique" and len(flagged_intervals) < 200:
                flagged_intervals.append(
                    {"line": line_no, "chrom": cols[0], "start": s0, "end": e0, "status": st}
                )

    tot_nuc = counts["unique"] + counts["ambiguous"] + counts["unlifted"]
    return {
        "input_file": str(path),
        "mode": "bed_coordinates",
        "chain_used": str(chain_path),
        "total_nuclear_intervals": tot_nuc,
        "unique_lifted": counts["unique"],
        "ambiguous": counts["ambiguous"],
        "unlifted": counts["unlifted"],
        "skipped_non_nuclear": counts["skipped_non_nuclear"],
        "flagged_intervals_preview": flagged_intervals,
    }


def run_check_command(
    input_path: Path,
    a0_map: A0Map,
    chain_path: Path,
    out_json: Path | None = None,
) -> dict[str, Any]:
    """Dispatch `tair12audit check` based on file extension (.bed/.bed.gz vs gene list)."""
    name_low = input_path.name.lower()
    if name_low.endswith((".bed", ".bed.gz", ".narrowpeak", ".narrowpeak.gz")):
        report = check_bed_file(input_path, chain_path)
    else:
        report = check_gene_list_file(input_path, a0_map)
    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report
