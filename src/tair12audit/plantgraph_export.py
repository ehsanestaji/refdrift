"""Export the Araport11 -> TAIR12 locus lookup index read by https://plantgraph.se/tair12."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path
from typing import Any

DATA_RELEASE = "refdrift-tair12-1.0.1"
SOURCE_ANNOTATION = "GCA_978657495.1"
LEGACY_FILE = "tair12_legacy_absent_agis.tsv"

README_DEPLOY = """# Araport11 -> TAIR12 locus lookup index ({release})

This folder holds data only. The lookup page that reads it is PlantGraph's own, at
https://plantgraph.se/tair12; refdrift does not ship a page or a tool.

Files: `tair12_agi_lookup_index.json` (and the same bytes gzipped, `.json.gz`, gzip mtime 0)
and `{legacy_file}`. The index records `data_release`, `source_annotation`, `git_commit` (the
last commit that changed the code under `src/`, `pyproject.toml` or `uv.lock`) and the SHA-256
of Supplementary Data Set S1 (`s1_sha256`). The JSON and its `.gz` are byte-reproducible, so
pin them by SHA-256.

Index layout: `loci[AGI]` holds `s` (symbol), `s11` (Araport11 symbol when different), `st`
(transition class), `sub`, `fate` (retired loci), `cot` (the loci behind `fate`), `mv` (the AGI
now names a different gene: `relocated_to_other_copy` or `neighbour_swap`), `b11`/`b12`
(biotypes), `c11`/`c12` (coordinates), `dtss`/`dtes` (absolute shifts, bp, as text),
`sdtss`/`sdtes` (signed shifts in transcript direction; positive = TAIR12 end downstream),
`o12`/`o11` (opposite-strand overlapping AGIs in TAIR12 / Araport11), `p` (protein conservation),
`tgt` (targets) and `act` (recommended action). Empty fields are omitted. `symbols` and `aliases`
map upper-case names to AGIs; `legacy` maps AGIs absent from both catalogs to their origin (also
in `{legacy_file}`).

{repaired} INSDC symbols written as '<name> <n>.00' by spreadsheet number formatting are repaired
to '<name><n>' ('<name>-<n>' when written with a leading minus, e.g. '-ARA 2.00' -> ARA-2); the
original text stays searchable: it is kept in `symbols`, mapped to the same AGI.
"""


CODE_PATHS = ("src", "pyproject.toml", "uv.lock")


def write_readme_deploy(out_dir: Path, repaired: int) -> None:
    """Write README_DEPLOY.md, the index folder's README, to out_dir.

    Separate from export_lookup_index so the README can be rewritten without rebuilding the index,
    whose bytes (and git_commit stamp) a release pins. repaired is the number of '.00' symbols
    repaired (235 in refdrift-tair12-1.0.1).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "README_DEPLOY.md").write_text(
        README_DEPLOY.format(release=DATA_RELEASE, legacy_file=LEGACY_FILE, repaired=repaired),
        encoding="utf-8",
    )


def current_git_commit(repo_root: Path) -> str:
    """Return the last commit that changed the code, with -dirty for uncommitted code edits.

    Only CODE_PATHS count, so committing regenerated data, manifests or the paper does not
    change the stamp (and therefore not the index checksum) on the next rebuild.
    """
    try:
        head = subprocess.run(
            ["git", "log", "-1", "--format=%H", "--", *CODE_PATHS],
            cwd=repo_root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
        dirty = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no", "--", *CODE_PATHS],
            cwd=repo_root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"
    if not head:
        return "unknown"
    return f"{head}-dirty" if dirty else head


def _int_or_none(v: str) -> int | None:
    return int(v) if v not in ("", None) else None


def _split(v: str | None, sep: str = ",") -> list[str]:
    return [x for x in (v or "").split(sep) if x]


# RefSeq splits multi-word gene_synonym phrases at their commas and sorts the pieces, so
# fragments such as "2", "''COLD", "INOSITOL(1" or "6-BISPHOSPHATASE" appear as values.
_LOCANT_FRAGMENT = re.compile(r"\d+'?-[A-Za-z]{3,}")


def _is_synonym_fragment(syn: str) -> bool:
    """True for a piece of a comma-split synonym phrase rather than a single-word name."""
    return bool(
        syn.isdigit()
        or "''" in syn
        or syn.endswith("-")
        or _LOCANT_FRAGMENT.match(syn)
        or any(syn.count(o) != syn.count(c) for o, c in ("()", "[]", "{}"))
    )


def _read_legacy(legacy_tsv: Path | None) -> dict[str, str]:
    if legacy_tsv is None or not legacy_tsv.exists():
        return {}
    with legacy_tsv.open(encoding="utf-8") as fh:
        return {r["agi"]: r["legacy_origin"] for r in csv.DictReader(fh, delimiter="\t")}


def export_lookup_index(
    s1_tsv: Path,
    out_dir: Path,
    legacy_tsv: Path | None = None,
    git_commit: str | None = None,
    insdc_symbols: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Write the lookup index (JSON + gz), the legacy-AGI table and a README to out_dir.

    Data only: the lookup page at https://plantgraph.se/tair12 is PlantGraph's.
    insdc_symbols maps AGIs to the original INSDC text of repaired symbols ("ARA 1.00"), which
    stays searchable in `symbols`.
    """
    insdc_symbols = insdc_symbols or {}
    out_dir.mkdir(parents=True, exist_ok=True)
    loci: dict[str, dict[str, Any]] = {}
    symbols: dict[str, list[str]] = {}
    aliases: dict[str, list[str]] = {}

    def _add(table: dict[str, list[str]], key: str, agi: str) -> None:
        agis = table.setdefault(key.upper(), [])
        if agi not in agis:
            agis.append(agi)

    with s1_tsv.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            agi = r["agi_id"]
            sym = r["gene_symbol"].strip()
            sym11 = (r.get("araport11_gene_symbol") or "").strip()
            c11 = (
                f"{r['araport11_chr']}:{r['araport11_start']}-{r['araport11_end']}"
                f"({r['araport11_strand']})"
                if r["araport11_chr"]
                else ""
            )
            c12 = (
                f"{r['tair12_colcc_chr']}:{r['tair12_colcc_start']}-{r['tair12_colcc_end']}"
                f"({r['tair12_strand']})"
                if r["tair12_colcc_chr"]
                else ""
            )
            rec: dict[str, Any] = {
                "s": sym,
                "s11": sym11 if sym11 and sym11.upper() != sym.upper() else "",
                "st": r["transition_class"],
                "sub": r["model_change_subtype"],
                "fate": r.get("retired_fate", ""),
                "cot": _split(r.get("colcc_overlap_targets")),
                "mv": r.get("tair12_moved_gene_kind", ""),
                "b11": r["araport11_biotype"],
                "b12": r["tair12_biotype"],
                "c11": c11,
                "c12": c12,
                "dtss": r["lifted_tss_shift_bp"],
                "dtes": r["lifted_tes_shift_bp"],
                "sdtss": _int_or_none(r.get("lifted_tss_shift_signed_bp", "")),
                "sdtes": _int_or_none(r.get("lifted_tes_shift_signed_bp", "")),
                "o12": _split(r.get("tair12_opposite_strand_overlap_agis")),
                "o11": _split(r.get("araport11_opposite_strand_overlap_agis")),
                "p": r["protein_conservation"],
                "tgt": r["replacement_or_colcc_overlap"],
                "act": r["recommended_action"],
            }
            loci[agi] = {k: v for k, v in rec.items() if v not in ("", None, [])}
            own = {agi.upper()}
            for name in (sym, sym11, insdc_symbols.get(agi, "")):
                if name:
                    _add(symbols, name, agi)
                    own.add(name.upper())
            for syn in _split(r.get("araport11_gene_synonyms"), "|"):
                if (
                    not re.search(r"\s", syn)
                    and syn.upper() not in own
                    and not _is_synonym_fragment(syn)
                ):
                    _add(aliases, syn, agi)

    legacy = _read_legacy(legacy_tsv)
    payload = {
        "version": f"TAIR12_{SOURCE_ANNOTATION}",
        "data_release": DATA_RELEASE,
        "source_annotation": SOURCE_ANNOTATION,
        "git_commit": git_commit or "unknown",
        "s1_sha256": hashlib.sha256(s1_tsv.read_bytes()).hexdigest(),
        "total_loci": len(loci),
        "loci": loci,
        "symbols": symbols,
        "aliases": aliases,
        "legacy": legacy,
    }
    json_bytes = json.dumps(payload, separators=(",", ":"), sort_keys=True).encode("utf-8")
    (out_dir / "tair12_agi_lookup_index.json").write_bytes(json_bytes)
    with (
        (out_dir / "tair12_agi_lookup_index.json.gz").open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz,
    ):
        gz.write(json_bytes)
    if legacy_tsv is not None and legacy_tsv.exists():
        (out_dir / LEGACY_FILE).write_bytes(legacy_tsv.read_bytes())

    write_readme_deploy(out_dir, repaired=len(insdc_symbols))
    return {
        "total_loci": len(loci),
        "indexed_symbols": len(symbols),
        "indexed_aliases": len(aliases),
        "legacy_agis": len(legacy),
    }
