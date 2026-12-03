"""Supplement attrition, legacy TAIR10 ID resolution, liftover sensitivity, and locus vignettes."""

from __future__ import annotations

import gzip
import json
import re
import zipfile
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.consequence import (
    TranscriptIndex,
    classify_snp,
    parse_transcripts,
)
from tair12audit.coordinates import sample_1001g_snps
from tair12audit.extract import extract_lists_from_path
from tair12audit.fetch import PoliteFetcher
from tair12audit.geo import ensure_sampled_geo_beds
from tair12audit.history import A0Map
from tair12audit.liftcheck import (
    ChainIndex,
    check_canonical_intron_dinucleotides,
    load_fasta,
    revcomp,
)
from tair12audit.stats import wilson_ci

AGI_NUC_RE = re.compile(r"\b(AT[1-5]G\d{5})\b", re.IGNORECASE)
TABULAR_EXTS = {".xlsx", ".xls", ".csv", ".tsv", ".txt", ".docx"}


def _scan_agis_in_gz(path: Path, prefix_filter: str | None = None) -> set[str]:
    out: set[str] = set()
    if not path.exists():
        return out
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if prefix_filter and not ln.startswith(prefix_filter):
                continue
            for m in AGI_NUC_RE.finditer(ln):
                out.add(m.group(1).upper())
    return out


def classify_legacy_unmatched_agis(
    members: list[dict[str, Any]],
    a0_map: A0Map,
    tair10_2010_agis: set[str],
    db_legacy_agis: set[str],
) -> dict[str, Any]:
    """Classify published nuclear AGIs absent from both Araport11 and TAIR12."""
    entry_counts: Counter[str] = Counter()
    distinct_map: dict[str, str] = {}
    for m in members:
        if m.get("h4_supplement"):
            continue
        for raw in m["nuclear_agis"]:
            agi = raw.upper().split(".", 1)[0]
            if a0_map.classify(agi).status != "not_found":
                continue
            if agi in tair10_2010_agis:
                cat = "retired_in_araport11_from_tair10"
            elif agi in db_legacy_agis:
                cat = "pre_tair10_legacy_in_databases"
            else:
                cat = "unmatched_nonexistent_or_typo"
            entry_counts[cat] += 1
            distinct_map[agi] = cat

    dist_counts = Counter(distinct_map.values())
    tot_entries = sum(entry_counts.values())
    legacy_entries = (
        entry_counts["retired_in_araport11_from_tair10"]
        + entry_counts["pre_tair10_legacy_in_databases"]
    )
    return {
        "total_absent_entries": tot_entries,
        "total_absent_distinct_agis": len(distinct_map),
        "verified_legacy_pre_araport11_entries": legacy_entries,
        "verified_legacy_share": round(legacy_entries / max(tot_entries, 1), 4),
        "entries_by_origin": dict(entry_counts),
        "distinct_agis_by_origin": dict(dist_counts),
    }


LEGACY_DB_SOURCES = (
    "ensembl_plants_63_gff3",
    "uniprot_up000006548_idmapping",
    "string_3702_v12_5_aliases",
    "ebi_goa_arabidopsis",
)


def legacy_source_agis(repo_root: Path, sources_cfg: dict[str, Any]) -> tuple[set[str], set[str]]:
    """Return (AGIs in the 2010 TAIR10 GFF3, AGIs in NCBI gene_history + legacy databases)."""
    src = sources_cfg["sources"]
    needed = ["ncbi_genbank_tair10_2010_gff3", "ncbi_gene_history", *LEGACY_DB_SOURCES]
    missing = [k for k in needed if not (repo_root / src[k]["local_path"]).exists()]
    if missing:
        raise FileNotFoundError(f"legacy AGI sources not downloaded: {', '.join(missing)}")
    t10_2010 = _scan_agis_in_gz(repo_root / src["ncbi_genbank_tair10_2010_gff3"]["local_path"])
    db_leg = _scan_agis_in_gz(
        repo_root / src["ncbi_gene_history"]["local_path"], prefix_filter="3702\t"
    )
    for k in LEGACY_DB_SOURCES:
        db_leg |= _scan_agis_in_gz(repo_root / src[k]["local_path"])
    return t10_2010, db_leg


def build_legacy_absent_agi_table(
    known_agis: set[str],
    tair10_2010_agis: set[str],
    db_legacy_agis: set[str],
) -> list[tuple[str, str]]:
    """List AGIs absent from Araport11 and TAIR12 with the origin categories used above.

    Uses the categories of classify_legacy_unmatched_agis; an AGI absent from this table and
    from both catalogs is unmatched (nonexistent or a typo).
    """
    rows = [(a, "retired_in_araport11_from_tair10") for a in tair10_2010_agis - known_agis]
    rows += [
        (a, "pre_tair10_legacy_in_databases")
        for a in db_legacy_agis - known_agis - tair10_2010_agis
    ]
    return sorted(rows)


def write_legacy_absent_agi_table(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
    out_path: Path | None = None,
) -> Path:
    """Write data/derived/legacy_absent_agis.tsv (agi, legacy_origin)."""
    t10_2010, db_leg = legacy_source_agis(repo_root, sources_cfg)
    known = set(a0_map.araport11_statuses) | set(a0_map.new_in_tair12)
    rows = build_legacy_absent_agi_table(known, t10_2010, db_leg)
    out = out_path or repo_root / "data/derived/legacy_absent_agis.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        "agi\tlegacy_origin\n" + "".join(f"{a}\t{o}\n" for a, o in rows), encoding="utf-8"
    )
    return out


def _has_tabular_member(files: list[Path]) -> bool:
    for f in files:
        suf = f.suffix.lower()
        if suf in TABULAR_EXTS:
            return True
        if suf == ".gz" and Path(f.name[:-3]).suffix.lower() in TABULAR_EXTS:
            return True
        if suf == ".zip":
            try:
                with zipfile.ZipFile(f) as zf:
                    for nm in zf.namelist():
                        s2 = Path(nm).suffix.lower()
                        if s2 in TABULAR_EXTS or (
                            s2 == ".gz" and Path(nm[:-3]).suffix.lower() in TABULAR_EXTS
                        ):
                            return True
            except Exception:
                continue
    return False


def classify_supplement_attrition(
    attempted_papers: list[dict[str, Any]],
    supplements_dir: Path,
) -> dict[str, Any]:
    """Break down downloaded packages lacking >=10-AGI lists by STROBE attrition reason."""
    counts: Counter[str] = Counter()
    for row in attempted_papers:
        if row.get("outcome") != "no_gene_list":
            continue
        pmcid = row["pmcid"]
        files = [f for f in supplements_dir.glob(f"{pmcid}*") if not f.name.endswith(".json")]
        if not files or not _has_tabular_member(files):
            counts["pdf_or_media_only_no_tabular"] += 1
            continue
        sub = []
        for f in files:
            try:
                sub.extend(extract_lists_from_path(f, min_nuclear_agis=1))
            except Exception:
                continue
        if sub:
            counts["tabular_with_1_to_9_nuclear_agis"] += 1
        else:
            counts["tabular_with_zero_nuclear_agis"] += 1
    return {"non_qualifying_downloaded_total": sum(counts.values()), "breakdown": dict(counts)}


def strict_liftover_sensitivity(
    araport11_gff: Path,
    geo_manifest: Path,
    chain: ChainIndex,
    t10: dict[str, str],
    col: dict[str, str],
    repo_root: Path,
    seed: int = 20261204,
) -> dict[str, Any]:
    """Evaluate tightened length-ratio (0.95-1.05) and >=95% identity on introns and peaks."""
    tx_exons: dict[str, list[tuple[str, int, int, str]]] = {}
    with gzip.open(araport11_gff, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) >= 9 and ps[2] == "exon":
                ch = normalize_nuclear_chrom(ps[0])
                if ch:
                    par = (
                        dict(kv.split("=", 1) for kv in ps[8].split(";") if "=" in kv)
                        .get("Parent", "")
                        .split(",")[0]
                    )
                    if par:
                        tx_exons.setdefault(par, []).append((ch, int(ps[3]) - 1, int(ps[4]), ps[6]))
    introns = {
        (ivs_s[i][0], ivs_s[i][2], ivs_s[i + 1][1], ivs_s[i][3])
        for ivs in tx_exons.values()
        for ivs_s in [sorted(ivs, key=lambda x: x[1])]
        for i in range(len(ivs_s) - 1)
        if ivs_s[i + 1][1] - ivs_s[i][2] >= 4
    }
    int_fail = int_tot = 0
    for ch, s0, e0, strand in sorted(introns):
        raw_t = t10[ch][s0:e0].upper()
        seq_t = raw_t if strand == "+" else revcomp(raw_t)
        if not check_canonical_intron_dinucleotides(seq_t):
            continue
        int_tot += 1
        st, tgt = chain.lift_interval(ch, s0, e0, strand)
        if st != "unique" or tgt is None:
            int_fail += 1
            continue
        q_chr, qs0, qe0, m_str = tgt
        seq_q = col[q_chr][qs0:qe0].upper()
        seq_q = seq_q if m_str == "+" else revcomp(seq_q)
        lr = (qe0 - qs0) / max(e0 - s0, 1)
        ok = check_canonical_intron_dinucleotides(seq_q) and (0.95 <= lr <= 1.05)
        if ok and len(seq_q) == len(seq_t):
            ok = sum(a == b for a, b in zip(seq_t, seq_q, strict=True)) / len(seq_t) >= 0.95
        int_fail += not ok

    geo_fail = geo_tot = 0
    for item in json.loads(geo_manifest.read_text(encoding="utf-8")):
        acc = item["accession"]
        raw_p = Path(item["local_path"])
        bed_p = raw_p if raw_p.is_absolute() else (repo_root / raw_p)
        if not bed_p.exists():
            continue
        intervals: list[tuple[str, int, int, str]] = []
        oob = False
        with gzip.open(bed_p, "rt", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                s = ln.strip()
                if not s or s.startswith(("#", "track", "browser")):
                    continue
                ps = s.split()
                if len(ps) < 3:
                    continue
                ch = normalize_nuclear_chrom(ps[0])
                if ch is None:
                    continue
                try:
                    s0, e0 = int(ps[1]), int(ps[2])
                except ValueError:
                    continue
                if s0 < 0 or e0 <= s0:
                    continue
                if e0 > len(t10[ch]):
                    oob = True
                    continue
                strand = ps[5] if len(ps) >= 6 and ps[5] in {"+", "-"} else "+"
                intervals.append((ch, s0, e0, strand))
        if oob or len(intervals) < 10:
            continue
        rng = np.random.default_rng(seed + sum(ord(c) for c in acc))
        if len(intervals) > 10_000:
            pick = sorted(int(i) for i in rng.choice(len(intervals), size=10_000, replace=False))
            intervals = [intervals[i] for i in pick]
        for ch, s0, e0, strand in intervals:
            geo_tot += 1
            st, tgt = chain.lift_interval(ch, s0, e0, strand)
            if st != "unique" or tgt is None:
                geo_fail += 1
                continue
            q_chr, qs0, qe0, m_str = tgt
            lr = (qe0 - qs0) / max(e0 - s0, 1)
            ok = 0.95 <= lr <= 1.05
            if ok and (qe0 - qs0) == (e0 - s0):
                t_seq = t10[ch][s0:e0].upper()
                q_seq = col[q_chr][qs0:qe0].upper()
                if m_str != strand:
                    q_seq = revcomp(q_seq)
                ok = (
                    sum(a == b for a, b in zip(t_seq, q_seq, strict=True)) / max(len(t_seq), 1)
                    >= 0.95
                )
            geo_fail += not ok

    return {
        "strict_introns": asdict(wilson_ci(int_fail, int_tot)),
        "strict_geo_peaks": asdict(wilson_ci(geo_fail, geo_tot)),
    }


def run_vignettes_and_attrition(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
    fetcher: PoliteFetcher,
) -> dict[str, Any]:
    """Compute M6 vignettes, M7 supplement attrition, M8 legacy IDs, and M9 strict liftover."""
    src = sources_cfg["sources"]
    for key in ("ncbi_genbank_tair10_2010_gff3", "ncbi_gene_history"):
        e = src[key]
        fetcher.download(
            key,
            e["url"],
            repo_root / e["local_path"],
            e["license"],
            e.get("expected_sha256"),
            e.get("release", ""),
        )
    t10_2010, db_leg = legacy_source_agis(repo_root, sources_cfg)

    members = json.loads(
        (repo_root / "data/derived/a1/confirmatory_list_members.json").read_text(encoding="utf-8")
    )
    legacy_res = classify_legacy_unmatched_agis(members, a0_map, t10_2010, db_leg)

    a1 = json.loads(
        (repo_root / "data/derived/a1/arm_a1_confirmatory_summary.json").read_text(encoding="utf-8")
    )
    attrition = classify_supplement_attrition(
        a1["attempted_papers"], repo_root / "data/raw/epmc/supplements"
    )

    path = lambda k: repo_root / src[k]["local_path"]  # noqa: E731
    t10 = {
        c: s
        for k, s in load_fasta(path("ncbi_tair10_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    col = {
        c: s
        for k, s in load_fasta(path("ncbi_tair12_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    chain = ChainIndex(repo_root / "data/derived/chains/TAIR10_to_ColCCv2.num.chain")
    geo_manifest = ensure_sampled_geo_beds(repo_root, fetcher, target_count=25, seed=20261204)
    strict_sens = strict_liftover_sensitivity(
        path("ncbi_araport11_tair10_gff3"), geo_manifest, chain, t10, col, repo_root
    )

    idx_a11 = TranscriptIndex(parse_transcripts(path("ncbi_araport11_tair10_gff3")))
    idx_t12 = TranscriptIndex(parse_transcripts(path("ncbi_tair12_gff3")))
    reservoirs, _ = sample_1001g_snps(path("ensembl_1001g_tair10_vcf"), t10, 20_000, 20261204)
    lost_ex = gained_ex = None
    for ch in sorted(reservoirs):
        for pos0, ref, alt in reservoirs[ch]:
            st, tgt = chain.lift_point(ch, pos0)
            if st != "unique" or tgt is None:
                continue
            q_chr, q_pos, q_str = tgt
            q_ref, q_alt = (ref, alt) if q_str == "+" else (revcomp(ref), revcomp(alt))
            if col[q_chr][q_pos].upper() != q_ref:
                continue
            c1, g1 = classify_snp(idx_a11, t10[ch], ch, pos0 + 1, alt)
            c2, g2 = classify_snp(idx_t12, col[q_chr], q_chr, q_pos + 1, q_alt)
            if lost_ex is None and c1 == "stop_or_start_change" and c2 == "intron" and g1 == g2:
                lost_ex = {
                    "chrom": ch,
                    "tair10_pos": pos0 + 1,
                    "colcc_pos": q_pos + 1,
                    "ref": ref,
                    "alt": alt,
                    "agi": sorted(g1)[0],
                    "araport11_consequence": c1,
                    "tair12_consequence": c2,
                }
            if gained_ex is None and c1 == "utr" and c2 == "stop_or_start_change" and g1 == g2:
                gained_ex = {
                    "chrom": ch,
                    "tair10_pos": pos0 + 1,
                    "colcc_pos": q_pos + 1,
                    "ref": ref,
                    "alt": alt,
                    "agi": sorted(g1)[0],
                    "araport11_consequence": c1,
                    "tair12_consequence": c2,
                }
            if lost_ex and gained_ex:
                break
        if lost_ex and gained_ex:
            break

    payload = {
        "supplement_attrition": attrition,
        "legacy_unmatched_agis": legacy_res,
        "strict_liftover_sensitivity": strict_sens,
        "vignettes": {
            "snp_stop_lost_to_intron": lost_ex,
            "snp_utr_to_stop_gained": gained_ex,
            "coding_split_example": {
                "araport11_agi": "AT1G29418",
                "tair12_targets": ["AT1G06243", "AT1G06247"],
            },
        },
    }
    out_p = repo_root / "data/derived/day1/vignettes_and_attrition.json"
    out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload
