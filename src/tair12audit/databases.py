"""Arm A3: Public database identifier auditors (RefSeq, Ensembl Plants, UniProt, STRING, GOA)."""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from tair12audit.extract import AGI_REGEX
from tair12audit.fetch import PoliteFetcher
from tair12audit.history import AFFECTED_CLASSES, A0Map
from tair12audit.stats import wilson_ci

EXACT_NUCLEAR_AGI_RE = re.compile(r"^(AT[1-5]G\d{4,5})(?:\.\d+)?$", re.IGNORECASE)


@dataclass(frozen=True)
class DatabaseAuditResult:
    """Snapshot classification of Arabidopsis nuclear AGIs in one public database."""

    resource: str
    release: str
    snapshot_date: str
    inferred_annotation_era: str
    total_nuclear_agis: int
    n_unchanged: int
    n_model_changed: int
    n_retired: int
    n_split: int
    n_merged: int
    n_reassigned: int
    n_new_in_tair12: int
    n_not_found: int
    n_stale_pre_tair12: int
    n_absent_from_tair12_total: int
    stale_wilson_95ci: dict[str, Any]
    absent_from_tair12_wilson_95ci: dict[str, Any]


def classify_agi_set(
    resource: str,
    release: str,
    loci: set[str],
    a0_map: A0Map,
    snapshot_date: str | None = None,
) -> DatabaseAuditResult:
    """Classify a distinct set of nuclear AGIs against A0Map and infer annotation era."""
    snap = snapshot_date or datetime.now(UTC).date().isoformat()
    counts: Counter[str] = Counter()
    nuclear = {
        agi.upper().split(".", 1)[0]
        for agi in loci
        if re.match(r"^AT[1-5]G\d{4,5}$", agi.upper().split(".", 1)[0])
    }

    for agi in sorted(nuclear):
        st = a0_map.classify(agi)
        counts[st.status] += 1

    n_stale = sum(counts[c] for c in AFFECTED_CLASSES)
    n_absent = n_stale + counts["not_found"]
    n_new = counts["new_in_tair12"]
    if n_new > 100 and n_stale == 0:
        era = "TAIR12"
    elif n_new >= 50 and n_stale > 0:
        era = "Mixed (pre-TAIR12 + TAIR12)"
    elif n_stale > 500:
        era = "Araport11 / TAIR10 (pre-TAIR12)"
    else:
        era = "Pre-TAIR12 subset"

    w_stale = wilson_ci(n_stale, len(nuclear))
    w_absent = wilson_ci(n_absent, len(nuclear))
    return DatabaseAuditResult(
        resource=resource,
        release=release,
        snapshot_date=snap,
        inferred_annotation_era=era,
        total_nuclear_agis=len(nuclear),
        n_unchanged=counts["unchanged"],
        n_model_changed=counts["model_changed"],
        n_retired=counts["retired"],
        n_split=counts["split"],
        n_merged=counts["merged"],
        n_reassigned=counts["reassigned"],
        n_new_in_tair12=n_new,
        n_not_found=counts["not_found"],
        n_stale_pre_tair12=n_stale,
        n_absent_from_tair12_total=n_absent,
        stale_wilson_95ci=asdict(w_stale),
        absent_from_tair12_wilson_95ci=asdict(w_absent),
    )


def extract_agis_from_gzip_text(path: Path) -> set[str]:
    """Extract all standard 5-digit nuclear AGIs from a gzipped text/TSV/GFF3 dump."""
    nuclear: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            for m in AGI_REGEX.finditer(line):
                ch = m.group(1).upper()
                if ch in {"1", "2", "3", "4", "5"}:
                    nuclear.add(f"AT{ch}G{m.group(2)}")
    return nuclear


def parse_ensembl_plants_gff_agis(gff_gz: Path) -> set[str]:
    """Extract top-level gene IDs (ID=gene:AT...) from Ensembl Plants GFF3."""
    agis: set[str] = set()
    gene_re = re.compile(r"ID=gene:(AT[1-5]G\d{4,5})", re.IGNORECASE)
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) >= 9:
                m = gene_re.search(p[8])
                if m:
                    agis.add(m.group(1).upper())
    return agis


def parse_refseq_feature_table_agis(ft_gz: Path) -> set[str]:
    """Extract top-level nuclear gene/pseudogene locus_tag entries from NCBI RefSeq."""
    agis: set[str] = set()
    with gzip.open(ft_gz, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ft_idx = header.index("# feature")
        lt_idx = header.index("locus_tag")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) > max(ft_idx, lt_idx) and p[ft_idx] in {"gene", "pseudogene"}:
                m = EXACT_NUCLEAR_AGI_RE.match(p[lt_idx].strip())
                if m:
                    agis.add(m.group(1).upper())
    return agis


def parse_uniprot_idmapping_agis(idmapping_gz: Path) -> set[str]:
    """Extract Gene_OrderedLocusName nuclear AGIs from UniProt UP000006548 idmapping."""
    agis: set[str] = set()
    with gzip.open(idmapping_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t", 2)
            if len(parts) == 3 and parts[1] == "Gene_OrderedLocusName":
                for tok in re.split(r"[;\s,]+", parts[2].strip()):
                    m = EXACT_NUCLEAR_AGI_RE.match(tok)
                    if m:
                        agis.add(m.group(1).upper())
    return agis


def parse_string_aliases_agis(aliases_gz: Path) -> set[str]:
    """Extract nuclear AGI locus aliases from STRING taxon 3702 aliases dump."""
    agis: set[str] = set()
    with gzip.open(aliases_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                m = EXACT_NUCLEAR_AGI_RE.match(parts[1].strip())
                if m:
                    agis.add(m.group(1).upper())
    return agis


def parse_ebi_goa_gaf_agis(gaf_gz: Path) -> set[str]:
    """Extract nuclear AGIs referenced in EBI GOA Arabidopsis GAF 2.2."""
    agis: set[str] = set()
    with gzip.open(gaf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 11:
                for syn in parts[10].split("|"):
                    m = EXACT_NUCLEAR_AGI_RE.match(syn.strip())
                    if m:
                        agis.add(m.group(1).upper())
    return agis


def run_databases_audit(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
    fetcher: PoliteFetcher,
    snapshot_date: str = "2026-11-30",
) -> list[DatabaseAuditResult]:
    """Download/verify all public database dumps, classify AGIs, and save Arm A3 outputs."""
    src_map = sources_cfg["sources"]
    keys = (
        "ncbi_araport11_feature_table",
        "ensembl_plants_63_gff3",
        "uniprot_up000006548_idmapping",
        "string_3702_v12_5_aliases",
        "ebi_goa_arabidopsis",
    )
    for k in keys:
        entry = src_map[k]
        fetcher.download(
            source_id=k,
            url=entry["url"],
            dest=repo_root / entry["local_path"],
            license_or_terms=entry["license"],
            expected_sha256=entry.get("expected_sha256"),
            notes=entry.get("release", ""),
        )

    specs = [
        (
            "NCBI RefSeq",
            src_map["ncbi_araport11_feature_table"]["release"],
            parse_refseq_feature_table_agis(
                repo_root / src_map["ncbi_araport11_feature_table"]["local_path"]
            ),
        ),
        (
            "Ensembl Plants",
            src_map["ensembl_plants_63_gff3"]["release"],
            parse_ensembl_plants_gff_agis(
                repo_root / src_map["ensembl_plants_63_gff3"]["local_path"]
            ),
        ),
        (
            "UniProtKB",
            src_map["uniprot_up000006548_idmapping"]["release"],
            parse_uniprot_idmapping_agis(
                repo_root / src_map["uniprot_up000006548_idmapping"]["local_path"]
            ),
        ),
        (
            "STRING",
            src_map["string_3702_v12_5_aliases"]["release"],
            parse_string_aliases_agis(
                repo_root / src_map["string_3702_v12_5_aliases"]["local_path"]
            ),
        ),
        (
            "EBI GOA",
            src_map["ebi_goa_arabidopsis"]["release"],
            parse_ebi_goa_gaf_agis(repo_root / src_map["ebi_goa_arabidopsis"]["local_path"]),
        ),
    ]

    results = [
        classify_agi_set(name, rel, agis, a0_map, snapshot_date=snapshot_date)
        for name, rel, agis in specs
    ]

    out_dir = repo_root / "data" / "derived" / "a3"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "arm_a3_databases.json").write_text(
        json.dumps([asdict(r) for r in results], indent=2) + "\n",
        encoding="utf-8",
    )
    tsv_path = out_dir / "arm_a3_databases.tsv"
    fields = [
        "resource",
        "release",
        "snapshot_date",
        "inferred_annotation_era",
        "total_nuclear_agis",
        "n_unchanged",
        "n_model_changed",
        "n_retired",
        "n_split",
        "n_merged",
        "n_reassigned",
        "n_new_in_tair12",
        "n_not_found",
        "n_stale_pre_tair12",
        "n_absent_from_tair12_total",
    ]
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in results:
            writer.writerow(asdict(r))

    return results
