"""Confirmatory 850-article stratified sampler using Europe PMC + NCBI PMC OA AWS S3."""

from __future__ import annotations

import hashlib
import io
import json
import threading
import time
import xml.etree.ElementTree as ET
import zipfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np

from tair12audit.corpus import EPMC_REST_BASE, CandidatePaper, CorpusDenominators
from tair12audit.extract import ExtractedGeneList, extract_lists_from_bytes
from tair12audit.fetch import DEFAULT_USER_AGENT, ProvenanceRecord, append_provenance
from tair12audit.resolve import PaperGeneList

PMC_S3_BASE = "https://pmc-oa-opendata.s3.amazonaws.com"
S3_NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
TABULAR_OR_ARCHIVE_EXTS = (".xlsx", ".xls", ".csv", ".tsv", ".txt", ".docx", ".zip", ".gz")


def fetch_full_year_pmc_frame(
    year: int,
    cache_dir: Path,
    provenance_log: Path,
    user_agent: str = DEFAULT_USER_AGENT,
) -> tuple[int, list[CandidatePaper]]:
    """Enumerate all open-access Arabidopsis articles with supplements in one year."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"full_frame_{year}.json"
    if cache_file.exists():
        saved = json.loads(cache_file.read_text(encoding="utf-8"))
        return int(saved["hit_count"]), [CandidatePaper(**p) for p in saved["papers"]]

    query = (
        '"Arabidopsis thaliana" AND OPEN_ACCESS:y AND IN_EPMC:y '
        f"AND HAS_SUPPL:y AND PUB_YEAR:{year}"
    )
    cursor = "*"
    hit_count = 0
    seen: set[str] = set()
    papers: list[CandidatePaper] = []

    with httpx.Client(headers={"User-Agent": user_agent}, follow_redirects=True, timeout=45.0) as c:
        page_idx = 0
        while True:
            page_idx += 1
            resp = None
            for attempt in range(5):
                time.sleep(0.35 + (1.5**attempt - 1.0))
                try:
                    resp = c.get(
                        f"{EPMC_REST_BASE}/search",
                        params={
                            "query": query,
                            "format": "json",
                            "resultType": "lite",
                            "pageSize": 1000,
                            "cursorMark": cursor,
                        },
                    )
                    resp.raise_for_status()
                    break
                except httpx.HTTPError:
                    if attempt == 4:
                        raise
            assert resp is not None
            payload = resp.json()
            if page_idx == 1:
                hit_count = int(payload.get("hitCount") or 0)
            results = payload.get("resultList", {}).get("result", [])
            if not results:
                break
            for item in results:
                pmcid = item.get("pmcid")
                if not pmcid or pmcid in seen:
                    continue
                seen.add(pmcid)
                papers.append(
                    CandidatePaper(
                        pmcid=str(pmcid),
                        pmid=item.get("pmid"),
                        doi=item.get("doi"),
                        pub_year=int(item.get("pubYear") or year),
                        journal=str(item.get("journalTitle") or "Unknown"),
                        title=str(item.get("title") or ""),
                        license_str=str(item.get("license") or "PMC Open Access Subset"),
                    )
                )
            next_cursor = payload.get("nextCursorMark")
            if not next_cursor or next_cursor == cursor:
                break
            cursor = str(next_cursor)

    serialized = json.dumps(
        {"year": year, "hit_count": hit_count, "papers": [asdict(p) for p in papers]},
        indent=2,
    ).encode("utf-8")
    tmp_cache = cache_dir / f".tmp_full_frame_{year}.json"
    tmp_cache.write_bytes(serialized)
    tmp_cache.replace(cache_file)
    append_provenance(
        provenance_log,
        ProvenanceRecord(
            source_id=f"epmc_full_frame_{year}",
            url=f"{EPMC_REST_BASE}/search?query={query}",
            final_url=f"{EPMC_REST_BASE}/search?query={query}",
            accessed_at=datetime.now(UTC).isoformat(),
            http_status=200,
            size_bytes=len(serialized),
            sha256=hashlib.sha256(serialized).hexdigest(),
            local_path=str(cache_file),
            license_or_terms="Europe PMC open-access metadata API",
            cached=False,
            notes=f"Cursor-paginated frame ({len(papers)} PMCIDs)",
        ),
    )
    return hit_count, papers


def select_confirmatory_850(
    repo_root: Path,
    provenance_log: Path,
    pilot_pmcids: set[str],
    per_year: int = 50,
    years: tuple[int, int] = (2010, 2026),
    seed: int = 20261204,
) -> tuple[int, int, list[CandidatePaper], list[CandidatePaper]]:
    """Select or load pinned 50/year stratified confirmatory sample plus backup H4 queue."""
    pinned_path = repo_root / "config" / "confirmatory_sample_850.json"
    if pinned_path.exists():
        saved = json.loads(pinned_path.read_text(encoding="utf-8"))
        return (
            int(saved["total_epmc_hits"]),
            int(saved["eligible_non_pilot_pmcids"]),
            [CandidatePaper(**p) for p in saved["sampled_850"]],
            [CandidatePaper(**p) for p in saved.get("h4_reserve", [])],
        )

    frame_dir = repo_root / "data" / "raw" / "epmc" / "confirmatory_candidates"
    total_hits = 0
    eligible_total = 0
    sampled: list[CandidatePaper] = []
    reserve_by_year: dict[int, list[CandidatePaper]] = {}
    year_list = list(range(years[0], years[1] + 1))

    def _load_yr(yr: int) -> tuple[int, int, list[CandidatePaper]]:
        tmp_log = frame_dir / f".prov_frame_{yr}.jsonl"
        hc, p_list = fetch_full_year_pmc_frame(yr, frame_dir, tmp_log)
        return yr, hc, p_list

    with ThreadPoolExecutor(max_workers=4) as pool:
        yr_frames = list(pool.map(_load_yr, year_list))

    for yr in year_list:
        tmp_log = frame_dir / f".prov_frame_{yr}.jsonl"
        if tmp_log.exists():
            with provenance_log.open("a", encoding="utf-8") as fh:
                fh.write(tmp_log.read_text(encoding="utf-8"))
            tmp_log.unlink(missing_ok=True)

    for yr, hc, papers in yr_frames:
        total_hits += hc
        eligible = sorted(
            [p for p in papers if p.pmcid not in pilot_pmcids],
            key=lambda x: x.pmcid,
        )
        eligible_total += len(eligible)
        rng = np.random.default_rng(seed + yr)
        perm = [eligible[int(i)] for i in rng.permutation(len(eligible))]
        sampled.extend(perm[:per_year])
        reserve_by_year[yr] = perm[per_year : per_year + 30]

    reserve_interleaved: list[CandidatePaper] = []
    for idx in range(30):
        for yr in sorted(reserve_by_year):
            if idx < len(reserve_by_year[yr]):
                reserve_interleaved.append(reserve_by_year[yr][idx])

    pinned_payload = {
        "random_seed": seed,
        "years": [years[0], years[1]],
        "per_year": per_year,
        "excluded_pilot_pmcids_count": len(pilot_pmcids),
        "total_epmc_hits": total_hits,
        "eligible_non_pilot_pmcids": eligible_total,
        "sampled_850": [asdict(p) for p in sampled],
        "h4_reserve": [asdict(p) for p in reserve_interleaved],
    }
    pinned_path.write_text(json.dumps(pinned_payload, indent=2) + "\n", encoding="utf-8")
    return total_hits, eligible_total, sampled, reserve_interleaved


def _fetch_from_pmc_s3(
    client: httpx.Client,
    paper: CandidatePaper,
    dest: Path,
    marker_skip: Path,
    max_bytes: int = 40_000_000,
) -> tuple[str, Path | None, ProvenanceRecord | None]:
    """Fetch tabular/archive supplements for PMCID from NIH PMC Open Access S3 bucket."""
    now = datetime.now(UTC).isoformat()
    list_url = f"{PMC_S3_BASE}/?list-type=2&prefix={paper.pmcid}."
    r_list = client.get(f"{PMC_S3_BASE}/", params={"list-type": "2", "prefix": f"{paper.pmcid}."})
    if r_list.status_code != 200:
        return "not_in_s3", None, None

    root = ET.fromstring(r_list.text)
    by_ver: dict[int, list[tuple[str, int]]] = {}
    for node in root.findall(f"{S3_NS}Contents"):
        key = node.findtext(f"{S3_NS}Key") or ""
        sz = int(node.findtext(f"{S3_NS}Size") or "0")
        if "/" not in key:
            continue
        ver_prefix, fname = key.split("/", 1)
        if not ver_prefix.startswith(f"{paper.pmcid}."):
            continue
        try:
            ver = int(ver_prefix.split(".", 1)[1])
        except ValueError:
            ver = 1
        by_ver.setdefault(ver, []).append((key, sz))

    if not by_ver:
        return "not_in_s3", None, None

    latest_ver = max(by_ver)
    art_base = f"{paper.pmcid}.{latest_ver}"
    main_body_names = {f"{art_base}.json", f"{art_base}.pdf", f"{art_base}.txt", f"{art_base}.xml"}

    supp_targets: list[tuple[str, str, int]] = []
    total_supp_sz = 0
    for key, sz in by_ver[latest_ver]:
        fname = key.split("/", 1)[1]
        if fname in main_body_names:
            continue
        if fname.lower().endswith(TABULAR_OR_ARCHIVE_EXTS):
            supp_targets.append((key, fname, sz))
            total_supp_sz += sz

    if total_supp_sz > max_bytes:
        marker_skip.write_text(
            json.dumps({"reason": "oversized", "bytes": total_supp_sz}),
            encoding="utf-8",
        )
        return "oversized", None, None

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for key, fname, _ in supp_targets:
            r_obj = client.get(f"{PMC_S3_BASE}/{key}")
            if r_obj.status_code == 200:
                zf.writestr(fname, r_obj.content)

    zip_bytes = buf.getvalue()
    tmp = dest.parent / f".{paper.pmcid}_{threading.get_ident()}.zip.part"
    tmp.write_bytes(zip_bytes)
    tmp.replace(dest)
    return (
        "ok",
        dest,
        ProvenanceRecord(
            source_id=f"pmc_s3_supp_{paper.pmcid}",
            url=list_url,
            final_url=f"{PMC_S3_BASE}/{art_base}/",
            accessed_at=now,
            http_status=200,
            size_bytes=len(zip_bytes),
            sha256=hashlib.sha256(zip_bytes).hexdigest(),
            local_path=str(dest),
            license_or_terms=f"NIH PMC Open Access Subset ({paper.license_str})",
            cached=False,
            notes=f"DOI:{paper.doi or 'na'} yr:{paper.pub_year} files:{len(supp_targets)}",
        ),
    )


def _download_paper_supplements(
    client: httpx.Client,
    paper: CandidatePaper,
    supp_dir: Path,
    max_bytes: int = 40_000_000,
) -> tuple[str, Path | None, ProvenanceRecord | None]:
    dest = supp_dir / f"{paper.pmcid}_supp.zip"
    marker_skip = supp_dir / f"{paper.pmcid}.skip.json"
    if dest.exists() and dest.stat().st_size > 0:
        return "ok", dest, None
    if marker_skip.exists():
        reason = json.loads(marker_skip.read_text(encoding="utf-8")).get("reason", "skipped")
        return str(reason), None, None

    for attempt in range(3):
        try:
            st, pth, rec = _fetch_from_pmc_s3(client, paper, dest, marker_skip, max_bytes=max_bytes)
            if st != "not_in_s3":
                return st, pth, rec
            break
        except httpx.HTTPError:
            time.sleep(0.4 * (attempt + 1))

    # Fallback to Europe PMC supplementaryFiles for non-NCBI Europe PMC open-access deposits
    url = f"{EPMC_REST_BASE}/{paper.pmcid}/supplementaryFiles"
    now = datetime.now(UTC).isoformat()
    for attempt in range(2):
        try:
            r = client.get(url, timeout=35.0)
            if r.status_code != 200:
                marker_skip.write_text(
                    json.dumps({"reason": "http_error", "status": r.status_code}),
                    encoding="utf-8",
                )
                return "http_error", None, None
            ct = (r.headers.get("content-type") or "").lower()
            if "xml" in ct or "html" in ct:
                marker_skip.write_text(json.dumps({"reason": "not_zip"}), encoding="utf-8")
                return "not_zip", None, None
            if len(r.content) > max_bytes:
                marker_skip.write_text(
                    json.dumps({"reason": "oversized", "bytes": len(r.content)}),
                    encoding="utf-8",
                )
                return "oversized", None, None
            tmp = supp_dir / f".{paper.pmcid}_{threading.get_ident()}.zip.part"
            tmp.write_bytes(r.content)
            tmp.replace(dest)
            return (
                "ok",
                dest,
                ProvenanceRecord(
                    source_id=f"epmc_supp_{paper.pmcid}",
                    url=url,
                    final_url=str(r.url),
                    accessed_at=now,
                    http_status=200,
                    size_bytes=len(r.content),
                    sha256=hashlib.sha256(r.content).hexdigest(),
                    local_path=str(dest),
                    license_or_terms=paper.license_str,
                    cached=False,
                    notes=f"DOI:{paper.doi or 'na'} year:{paper.pub_year}",
                ),
            )
        except httpx.HTTPError:
            time.sleep(0.5 * (attempt + 1))
    return "http_error", None, None


def _extract_zip_worker(args: tuple[str, int]) -> list[ExtractedGeneList]:
    zpath = Path(args[0])
    return extract_lists_from_bytes(zpath.read_bytes(), zpath.name, min_nuclear_agis=args[1])


def run_confirmatory_sample_extraction(
    papers: list[CandidatePaper],
    total_hits: int,
    eligible_total: int,
    raw_dir: Path,
    provenance_log: Path,
    min_nuclear_agis: int = 10,
    max_workers: int = 16,
) -> tuple[CorpusDenominators, list[PaperGeneList], list[dict[str, Any]]]:
    """Retrieve open-access supplementary files via PMC S3 + Europe PMC and extract lists."""
    supp_dir = raw_dir / "epmc" / "supplements"
    supp_dir.mkdir(parents=True, exist_ok=True)
    prov_lock = threading.Lock()

    limits = httpx.Limits(max_connections=max_workers + 4, max_keepalive_connections=max_workers)
    with httpx.Client(
        headers={"User-Agent": DEFAULT_USER_AGENT},
        follow_redirects=True,
        timeout=httpx.Timeout(connect=10.0, read=30.0, write=10.0, pool=30.0),
        limits=limits,
    ) as client:

        def _fetch_one(paper: CandidatePaper) -> tuple[CandidatePaper, str, Path | None]:
            st, pth, rec = _download_paper_supplements(client, paper, supp_dir)
            if rec is not None:
                with prov_lock:
                    append_provenance(provenance_log, rec)
            return paper, st, pth

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            fetched = list(pool.map(_fetch_one, papers))

    years_sorted = sorted({p.pub_year for p in papers})
    denom = CorpusDenominators(
        years_queried=years_sorted,
        total_epmc_hits_across_years=total_hits,
        candidate_papers_pooled=eligible_total,
    )
    collected: list[PaperGeneList] = []
    attempted_log: list[dict[str, Any]] = []

    ok_indices = [i for i, (_, st, zp) in enumerate(fetched) if st == "ok" and zp is not None]
    extracted_by_idx: dict[int, list[ExtractedGeneList]] = {}
    if ok_indices:
        tasks = [(str(fetched[i][2]), min_nuclear_agis) for i in ok_indices]
        with ProcessPoolExecutor(max_workers=8) as proc_pool:
            for idx_pos, res_lists in zip(
                ok_indices, proc_pool.map(_extract_zip_worker, tasks), strict=True
            ):
                extracted_by_idx[idx_pos] = res_lists

    for i, (paper, status, zip_path) in enumerate(fetched):
        denom.papers_attempted += 1
        if status == "oversized":
            denom.archives_skipped_oversized += 1
            attempted_log.append({**asdict(paper), "outcome": "oversized", "lists_found": 0})
            continue
        if status != "ok" or zip_path is None:
            denom.archives_http_missing_or_error += 1
            attempted_log.append({**asdict(paper), "outcome": status, "lists_found": 0})
            continue

        denom.archives_downloaded += 1
        extracted = extracted_by_idx.get(i, [])
        if not extracted:
            attempted_log.append({**asdict(paper), "outcome": "no_gene_list", "lists_found": 0})
            continue

        denom.papers_with_qualifying_lists += 1
        denom.qualifying_lists += len(extracted)
        attempted_log.append(
            {**asdict(paper), "outcome": "qualifying_lists", "lists_found": len(extracted)}
        )
        for ext_list in extracted:
            collected.append(
                PaperGeneList(
                    paper_id=paper.pmcid,
                    pmcid=paper.pmcid,
                    doi=paper.doi,
                    pub_year=paper.pub_year,
                    journal=paper.journal,
                    extracted=ext_list,
                )
            )

    return denom, collected, attempted_log
