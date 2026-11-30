"""Arm A1 robustness: list-size strata, list-type screens, deduplication, and design weights."""

from __future__ import annotations

import csv
import json
import math
import random
import re
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import Any

from tair12audit.history import A0Map
from tair12audit.stats import cluster_bootstrap_ci, logistic_multi, wilson_ci

SIZE_BINS: tuple[tuple[int, int], ...] = (
    (10, 49),
    (50, 199),
    (200, 999),
    (1000, 4999),
    (5000, 10**9),
)
CURATED_MAX_GENES = 500
GENOME_SCALE_MIN = 5000
# Header terms indicating a column of best-hit Arabidopsis annotations for another species.
HOMOLOG_HEADER = re.compile(
    r"(vitis|vitvi|hibiscus|populus|poplar|oryza|zea mays|glycine|solanum|brassica|"
    r"homolog|ortholog|best[ _-]?hit|blast|\bxp_\d|\bnp_\d|\bvit_|\[[a-z]+ [a-z]+\])",
    re.IGNORECASE,
)


def _load_rows(lists_tsv: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with lists_tsv.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(
                {
                    "paper_id": r["paper_id"],
                    "year": int(r["pub_year"]),
                    "header": r["column_header"],
                    "prim": r["is_primary_id_column"] == "True",
                    "frac": float(r["agi_row_fraction"]),
                    "n": int(r["n_nuclear"]),
                    "n_aff": int(r["n_affected"]),
                    "n_not_found": int(r["n_not_found"]),
                    "n_new": int(r["n_new_in_tair12"]),
                    "aff": r["is_affected"] == "True",
                    "affected_loci": [x for x in r["affected_loci"].split(",") if x],
                    "key": (r["source_file"], r["sheet_or_table"], r["column_index"]),
                }
            )
    return rows


def list_category(row: dict[str, Any]) -> str:
    """Heuristic list-type screen; authors' double-coded sample is the reference standard."""
    if row["frac"] < 0.5:
        return "description_column"
    if HOMOLOG_HEADER.search(row["header"]):
        return "cross_species_homolog"
    if row["n"] >= GENOME_SCALE_MIN:
        return "genome_scale_table"
    return "arabidopsis_gene_list"


def _share(rows: list[dict[str, Any]], seed: int, n_boot: int) -> dict[str, Any]:
    by_paper: dict[str, list[int]] = defaultdict(list)
    for r in rows:
        by_paper[r["paper_id"]].append(int(r["aff"]))
    w = wilson_ci(sum(r["aff"] for r in rows), len(rows))
    b = cluster_bootstrap_ci(by_paper, n_boot=n_boot, seed=seed)
    papers_aff = sum(1 for v in by_paper.values() if any(v))
    return {
        "wilson": asdict(w),
        "cluster_bootstrap": asdict(b),
        "n_papers": len(by_paper),
        "per_paper": asdict(wilson_ci(papers_aff, len(by_paper))),
    }


def _gene_sets(members_json: Path) -> dict[tuple[str, str, str], frozenset[str]]:
    members = json.loads(members_json.read_text(encoding="utf-8"))
    return {
        (m["source_file"], m["sheet_or_table"], str(m["column_index"])): frozenset(
            m["nuclear_agis"]
        )
        for m in members
        if not m.get("h4_supplement")
    }


def run_a1_robustness(
    repo_root: Path,
    a0_map: A0Map,
    seed: int = 20261204,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Compute size-stratified, screened, deduplicated, and design-weighted Arm A1 estimates."""
    a1_dir = repo_root / "data" / "derived" / "a1"
    rows = _load_rows(a1_dir / "confirmatory_lists.tsv")
    sets = _gene_sets(a1_dir / "confirmatory_list_members.json")

    strata = {}
    for lo, hi in SIZE_BINS:
        sub = [r for r in rows if lo <= r["n"] <= hi]
        label = f"{lo}-{hi}" if hi < 10**9 else f">={lo}"
        strata[label] = {
            **asdict(wilson_ci(sum(r["aff"] for r in sub), len(sub))),
            "per_entry_rate": round(
                sum(r["n_aff"] for r in sub) / max(sum(r["n"] for r in sub), 1), 6
            ),
        }

    model = logistic_multi(
        {
            "log10_list_size": [math.log10(r["n"]) for r in rows],
            "year_minus_2010": [r["year"] - 2010 for r in rows],
            "primary_id_column": [float(r["prim"]) for r in rows],
        },
        [int(r["aff"]) for r in rows],
    )

    cats = Counter(list_category(r) for r in rows)
    by_cat = {
        c: asdict(wilson_ci(sum(r["aff"] for r in rows if list_category(r) == c), n))
        for c, n in sorted(cats.items())
    }

    curated = [
        r
        for r in rows
        if r["prim"] and r["n"] <= CURATED_MAX_GENES and list_category(r) == "arabidopsis_gene_list"
    ]

    seen: set[tuple[str, frozenset[str]]] = set()
    dedup: list[dict[str, Any]] = []
    for r in rows:
        k = (r["paper_id"], sets.get(r["key"], frozenset(r["key"])))
        if k not in seen:
            seen.add(k)
            dedup.append(r)
    dedup_curated = [r for r in dedup if r in curated]

    frame = json.loads(
        (repo_root / "data" / "derived" / "corpus_oa_representativeness.json").read_text()
    )
    weight = {int(y): v["oa_suppl"] / 50.0 for y, v in frame["annual_counts"].items()}
    wl = sum(weight[r["year"]] * r["aff"] for r in rows) / sum(weight[r["year"]] for r in rows)
    paper_aff: dict[str, bool] = defaultdict(bool)
    paper_year: dict[str, int] = {}
    for r in rows:
        paper_aff[r["paper_id"]] |= r["aff"]
        paper_year[r["paper_id"]] = r["year"]
    wp = sum(weight[paper_year[p]] * a for p, a in paper_aff.items()) / sum(
        weight[paper_year[p]] for p in paper_aff
    )

    total_entries = sum(r["n"] for r in rows)
    total_aff = sum(r["n_aff"] for r in rows)
    genome_removed = sum(
        1
        for s in a0_map.araport11_statuses.values()
        if s.status in {"retired", "reassigned", "merged", "split"}
    )
    genome_total = len(a0_map.araport11_statuses)
    biotype_aff: Counter[str] = Counter()
    for r in rows:
        for agi in r["affected_loci"]:
            st = a0_map.araport11_statuses.get(agi)
            biotype_aff[st.araport11_biotype if st else "unknown"] += 1
    biotype_genome: Counter[str] = Counter(
        s.araport11_biotype
        for s in a0_map.araport11_statuses.values()
        if s.status in {"retired", "reassigned", "merged", "split"}
    )
    aff_counts = [r["n_aff"] for r in rows if r["aff"]]

    out = {
        "n_lists": len(rows),
        "list_size_quantiles": {
            q: int(sorted(r["n"] for r in rows)[int(q_f * (len(rows) - 1))])
            for q, q_f in (("p25", 0.25), ("median", 0.5), ("p75", 0.75))
        },
        "size_strata": strata,
        "logistic_model": model,
        "list_category_counts": dict(cats),
        "list_category_affected": by_cat,
        "curated_primary_lists": _share(curated, seed, n_boot),
        "deduplicated_all_lists": {"n_lists": len(dedup), **_share(dedup, seed, n_boot)},
        "deduplicated_curated_lists": {
            "n_lists": len(dedup_curated),
            **_share(dedup_curated, seed, n_boot),
        },
        "design_weighted": {"per_list": round(wl, 4), "per_paper": round(wp, 4)},
        "affected_lists_with_one_affected_agi": sum(1 for c in aff_counts if c == 1),
        "affected_lists_with_at_most_two": sum(1 for c in aff_counts if c <= 2),
        "per_entry_rate": round(total_aff / total_entries, 6),
        "genome_removed_rate": round(genome_removed / genome_total, 6),
        "entry_depletion_fold": round(
            (genome_removed / genome_total) / (total_aff / total_entries), 2
        ),
        "affected_entries_by_araport11_biotype": dict(biotype_aff),
        "genome_removed_by_araport11_biotype": dict(biotype_genome),
        "entries_absent_from_araport11_and_tair12": sum(r["n_not_found"] for r in rows),
        "lists_with_absent_entries": sum(1 for r in rows if r["n_not_found"]),
        "entries_new_in_tair12": sum(r["n_new"] for r in rows),
        "lists_with_new_in_tair12_entries": sum(1 for r in rows if r["n_new"]),
    }
    (a1_dir / "a1_robustness.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    write_coding_sheet(rows, a1_dir / "list_type_coding_sheet_100.tsv", seed=seed)
    return out


def write_coding_sheet(rows: list[dict[str, Any]], path: Path, seed: int, n: int = 100) -> None:
    """Random 100-list sheet for independent manual list-type coding by both authors."""
    rng = random.Random(seed)
    pick = rng.sample(range(len(rows)), min(n, len(rows)))
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(
            [
                "paper_id",
                "source_file",
                "sheet_or_table",
                "column_index",
                "header",
                "n_nuclear",
                "heuristic_category",
                "coder_EE",
                "coder_JFM",
            ]
        )
        for i in sorted(pick):
            r = rows[i]
            w.writerow(
                [
                    r["paper_id"],
                    *r["key"],
                    r["header"].replace("\t", " "),
                    r["n"],
                    list_category(r),
                    "",
                    "",
                ]
            )
