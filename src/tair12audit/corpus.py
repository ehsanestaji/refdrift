"""Europe PMC open-access Arabidopsis corpus sampler and supplementary archive fetcher."""

from __future__ import annotations

import hashlib
import json
import time
from collections import Counter
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np

from tair12audit.extract import ExtractedGeneList, extract_lists_from_bytes
from tair12audit.fetch import DEFAULT_USER_AGENT, ProvenanceRecord, append_provenance
from tair12audit.resolve import PaperGeneList

EPMC_REST_BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest"


@dataclass(frozen=True)
class CandidatePaper:
    """Metadata for an open-access Europe PMC article with supplementary files."""

    pmcid: str
    pmid: str | None
    doi: str | None
    pub_year: int
    journal: str
    title: str
    license_str: str


@dataclass
class CorpusDenominators:
    """Exact flow-diagram denominators for sampled Europe PMC papers."""

    years_queried: list[int]
    total_epmc_hits_across_years: int = 0
    candidate_papers_pooled: int = 0
    papers_attempted: int = 0
    archives_downloaded: int = 0
    archives_http_missing_or_error: int = 0
    archives_skipped_oversized: int = 0
    papers_with_qualifying_lists: int = 0
    qualifying_lists: int = 0


def fetch_year_candidates(
    year: int,
    cache_dir: Path,
    provenance_log: Path,
    page_size: int = 100,
    user_agent: str = DEFAULT_USER_AGENT,
) -> tuple[int, list[CandidatePaper]]:
    """Query Europe PMC for open-access Arabidopsis articles with supplements in one year."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"candidates_{year}.json"

    if cache_file.exists():
        raw = json.loads(cache_file.read_text(encoding="utf-8"))
    else:
        query = (
            '"Arabidopsis thaliana" AND OPEN_ACCESS:y AND IN_EPMC:y '
            f"AND HAS_SUPPL:y AND PUB_YEAR:{year}"
        )
        url = f"{EPMC_REST_BASE}/search"
        params = {"query": query, "format": "json", "resultType": "lite", "pageSize": page_size}
        with httpx.Client(
            headers={"User-Agent": user_agent},
            follow_redirects=True,
            timeout=30.0,
        ) as client:
            resp = client.get(url, params=params)
            resp.raise_for_status()
            content = resp.content
            cache_file.write_bytes(content)
            append_provenance(
                provenance_log,
                ProvenanceRecord(
                    source_id=f"epmc_candidates_{year}",
                    url=str(resp.url),
                    final_url=str(resp.url),
                    accessed_at=datetime.now(UTC).isoformat(),
                    http_status=resp.status_code,
                    size_bytes=len(content),
                    sha256=hashlib.sha256(content).hexdigest(),
                    local_path=str(cache_file),
                    license_or_terms="Europe PMC open-access metadata API",
                    cached=False,
                ),
            )
            raw = resp.json()

    hit_count = int(raw.get("hitCount") or 0)
    papers: list[CandidatePaper] = []
    for item in raw.get("resultList", {}).get("result", []):
        pmcid = item.get("pmcid")
        if not pmcid:
            continue
        papers.append(
            CandidatePaper(
                pmcid=pmcid,
                pmid=item.get("pmid"),
                doi=item.get("doi"),
                pub_year=int(item.get("pubYear") or year),
                journal=str(item.get("journalTitle") or "Unknown"),
                title=str(item.get("title") or ""),
                license_str=str(item.get("license") or "PMC Open Access Subset"),
            )
        )
    return hit_count, papers


def build_stratified_queue(
    by_year: dict[int, list[CandidatePaper]],
    seed: int = 20261130,
) -> list[CandidatePaper]:
    """Deterministically shuffle within each year and interleave round-robin across years."""
    rng = np.random.default_rng(seed)
    shuffled_years: dict[int, list[CandidatePaper]] = {}
    for yr in sorted(by_year):
        items = list(by_year[yr])
        perm = rng.permutation(len(items))
        shuffled_years[yr] = [items[int(i)] for i in perm]

    queue: list[CandidatePaper] = []
    seen_pmcids: set[str] = set()
    max_len = max((len(v) for v in shuffled_years.values()), default=0)
    for idx in range(max_len):
        for yr in sorted(shuffled_years):
            bucket = shuffled_years[yr]
            if idx < len(bucket):
                cand = bucket[idx]
                if cand.pmcid not in seen_pmcids:
                    seen_pmcids.add(cand.pmcid)
                    queue.append(cand)
    return queue


def download_supplementary_zip(
    paper: CandidatePaper,
    supp_dir: Path,
    provenance_log: Path,
    max_bytes: int = 40_000_000,
    user_agent: str = DEFAULT_USER_AGENT,
) -> tuple[str, Path | None]:
    """Download {pmcid}/supplementaryFiles zip with size cap and caching."""
    supp_dir.mkdir(parents=True, exist_ok=True)
    dest = supp_dir / f"{paper.pmcid}_supp.zip"
    marker_skip = supp_dir / f"{paper.pmcid}.skip.json"

    if dest.exists() and dest.stat().st_size > 0:
        return "ok", dest
    if marker_skip.exists():
        reason = json.loads(marker_skip.read_text(encoding="utf-8")).get("reason", "skipped")
        return str(reason), None

    url = f"{EPMC_REST_BASE}/{paper.pmcid}/supplementaryFiles"
    now = datetime.now(UTC).isoformat()
    tmp = dest.with_suffix(".zip.part")
    digest = hashlib.sha256()
    total = 0

    try:
        with httpx.Client(
            headers={"User-Agent": user_agent},
            follow_redirects=True,
            timeout=45.0,
        ) as client:
            with client.stream("GET", url) as resp:
                if resp.status_code != 200:
                    marker_skip.write_text(
                        json.dumps({"reason": "http_error", "status": resp.status_code}),
                        encoding="utf-8",
                    )
                    append_provenance(
                        provenance_log,
                        ProvenanceRecord(
                            source_id=f"epmc_supp_{paper.pmcid}",
                            url=url,
                            final_url=str(resp.url),
                            accessed_at=now,
                            http_status=resp.status_code,
                            size_bytes=0,
                            sha256=None,
                            local_path=None,
                            license_or_terms=paper.license_str,
                            cached=False,
                            notes=f"HTTP {resp.status_code}",
                        ),
                    )
                    return "http_error", None

                ct_header = (resp.headers.get("content-type") or "").lower()
                if "xml" in ct_header or "html" in ct_header:
                    marker_skip.write_text(
                        json.dumps({"reason": "not_zip_content_type", "content_type": ct_header}),
                        encoding="utf-8",
                    )
                    return "not_zip", None

                cl_header = int(resp.headers.get("content-length") or 0)
                if cl_header > max_bytes:
                    marker_skip.write_text(
                        json.dumps({"reason": "oversized", "bytes": cl_header}),
                        encoding="utf-8",
                    )
                    return "oversized", None

                with tmp.open("wb") as fh:
                    for chunk in resp.iter_bytes(chunk_size=256 * 1024):
                        total += len(chunk)
                        if total > max_bytes:
                            tmp.unlink(missing_ok=True)
                            marker_skip.write_text(
                                json.dumps({"reason": "oversized", "bytes": total}),
                                encoding="utf-8",
                            )
                            return "oversized", None
                        fh.write(chunk)
                        digest.update(chunk)
    except httpx.HTTPError as exc:
        tmp.unlink(missing_ok=True)
        marker_skip.write_text(
            json.dumps({"reason": "http_error", "detail": str(exc)}),
            encoding="utf-8",
        )
        return "http_error", None

    tmp.replace(dest)
    append_provenance(
        provenance_log,
        ProvenanceRecord(
            source_id=f"epmc_supp_{paper.pmcid}",
            url=url,
            final_url=url,
            accessed_at=now,
            http_status=200,
            size_bytes=total,
            sha256=digest.hexdigest(),
            local_path=str(dest),
            license_or_terms=paper.license_str,
            cached=False,
            notes=f"DOI:{paper.doi or 'na'} year:{paper.pub_year}",
        ),
    )
    return "ok", dest


def sample_killtest_lists(
    raw_dir: Path,
    provenance_log: Path,
    years: tuple[int, int] = (2010, 2026),
    target_min_lists: int = 35,
    target_max_lists: int = 50,
    min_distinct_papers: int = 15,
    min_nuclear_agis: int = 10,
    seed: int = 20261130,
) -> tuple[CorpusDenominators, list[PaperGeneList], list[dict[str, Any]]]:
    """Sample open-access Arabidopsis papers across years until 30-50 gene lists are extracted."""
    year_list = list(range(years[0], years[1] + 1))
    denom = CorpusDenominators(years_queried=year_list)
    by_year: dict[int, list[CandidatePaper]] = {}
    cand_dir = raw_dir / "epmc" / "candidates"
    supp_dir = raw_dir / "epmc" / "supplements"

    for yr in year_list:
        hits, papers = fetch_year_candidates(yr, cand_dir, provenance_log)
        denom.total_epmc_hits_across_years += hits
        denom.candidate_papers_pooled += len(papers)
        by_year[yr] = papers

    queue = build_stratified_queue(by_year, seed=seed)
    collected: list[PaperGeneList] = []
    attempted_log: list[dict[str, Any]] = []

    for paper in queue:
        if (
            len(collected) >= target_min_lists
            and denom.papers_with_qualifying_lists >= min_distinct_papers
        ):
            break

        denom.papers_attempted += 1
        status, zip_path = download_supplementary_zip(paper, supp_dir, provenance_log)
        if status == "oversized":
            denom.archives_skipped_oversized += 1
            attempted_log.append({**asdict(paper), "outcome": "oversized", "lists_found": 0})
            continue
        if status != "ok" or zip_path is None:
            denom.archives_http_missing_or_error += 1
            attempted_log.append({**asdict(paper), "outcome": status, "lists_found": 0})
            continue

        denom.archives_downloaded += 1
        extracted: list[ExtractedGeneList] = extract_lists_from_bytes(
            zip_path.read_bytes(),
            zip_path.name,
            min_nuclear_agis=min_nuclear_agis,
        )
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


def audit_open_access_representativeness(
    cache_dir: Path,
    provenance_log: Path,
    years: tuple[int, int] = (2010, 2026),
    user_agent: str = DEFAULT_USER_AGENT,
) -> dict[str, Any]:
    """Compare total vs open-access Arabidopsis articles and top journal mixes (2010-2026)."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    annual: dict[str, dict[str, Any]] = {}
    all_journals: Counter[str] = Counter()
    oa_journals: Counter[str] = Counter()
    total_all = 0
    total_oa = 0
    total_oa_suppl = 0

    with httpx.Client(
        headers={"User-Agent": user_agent},
        follow_redirects=True,
        timeout=30.0,
    ) as client:
        for yr in range(years[0], years[1] + 1):
            for tag, q_str in (
                ("all", f'"Arabidopsis thaliana" AND PUB_YEAR:{yr}'),
                ("oa", f'"Arabidopsis thaliana" AND OPEN_ACCESS:y AND PUB_YEAR:{yr}'),
                (
                    "oa_suppl",
                    (
                        '"Arabidopsis thaliana" AND OPEN_ACCESS:y AND IN_EPMC:y '
                        f"AND HAS_SUPPL:y AND PUB_YEAR:{yr}"
                    ),
                ),
            ):
                cfile = cache_dir / f"rep_{tag}_{yr}.json"
                if cfile.exists():
                    data = json.loads(cfile.read_text(encoding="utf-8"))
                else:
                    resp = None
                    for attempt in range(6):
                        time.sleep(0.5 + (2.0**attempt - 1.0))
                        try:
                            resp = client.get(
                                f"{EPMC_REST_BASE}/search",
                                params={
                                    "query": q_str,
                                    "format": "json",
                                    "resultType": "lite",
                                    "pageSize": 100,
                                },
                                timeout=60.0,
                            )
                            resp.raise_for_status()
                            break
                        except httpx.HTTPError:
                            if attempt == 5:
                                raise
                    assert resp is not None
                    cfile.write_bytes(resp.content)
                    append_provenance(
                        provenance_log,
                        ProvenanceRecord(
                            source_id=f"epmc_rep_{tag}_{yr}",
                            url=str(resp.url),
                            final_url=str(resp.url),
                            accessed_at=datetime.now(UTC).isoformat(),
                            http_status=resp.status_code,
                            size_bytes=len(resp.content),
                            sha256=hashlib.sha256(resp.content).hexdigest(),
                            local_path=str(cfile),
                            license_or_terms="Europe PMC metadata API",
                            cached=False,
                        ),
                    )
                    data = resp.json()

                hc = int(data.get("hitCount") or 0)
                annual.setdefault(str(yr), {})[tag] = hc
                items = data.get("resultList", {}).get("result", [])
                if tag == "all":
                    total_all += hc
                    for it in items:
                        j = str(it.get("journalTitle") or "").strip()
                        if j:
                            all_journals[j] += 1
                elif tag == "oa":
                    total_oa += hc
                    for it in items:
                        j = str(it.get("journalTitle") or "").strip()
                        if j:
                            oa_journals[j] += 1
                else:
                    total_oa_suppl += hc

            yr_rec = annual[str(yr)]
            yr_rec["oa_share"] = round(yr_rec["oa"] / max(yr_rec["all"], 1), 4)

    return {
        "years": [years[0], years[1]],
        "total_arabidopsis_hits": total_all,
        "total_open_access_hits": total_oa,
        "overall_open_access_share": round(total_oa / max(total_all, 1), 4),
        "total_oa_with_supplements_hits": total_oa_suppl,
        "annual_counts": annual,
        "top_15_journals_all_sampled": dict(all_journals.most_common(15)),
        "top_15_journals_oa_sampled": dict(oa_journals.most_common(15)),
    }
