"""Seeded NCBI GEO BED discovery and SHA-256-verified clean-clone retrieval."""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import httpx
import numpy as np
import yaml

from tair12audit.fetch import PoliteFetcher


def ensure_sampled_geo_beds(
    repo_root: Path,
    fetcher: PoliteFetcher,
    target_count: int = 25,
    seed: int = 20261204,
) -> Path:
    """Ensure sampled GEO BED files exist on disk and return sampled_geo_beds.json path."""
    geo_dir = repo_root / "data" / "raw" / "geo"
    geo_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = geo_dir / "sampled_geo_beds.json"
    pinned_cfg_path = repo_root / "config" / "geo_beds.yaml"

    if pinned_cfg_path.exists():
        cfg = yaml.safe_load(pinned_cfg_path.read_text(encoding="utf-8")) or {}
        records: list[dict[str, Any]] = []
        for entry in cfg.get("series", []):
            acc = str(entry["accession"])
            rel_path = str(entry["local_path"])
            dest = repo_root / rel_path
            rec = fetcher.download(
                source_id=f"geo_{acc}",
                url=str(entry["url"]),
                dest=dest,
                license_or_terms="NCBI GEO public deposit",
                expected_sha256=entry.get("expected_sha256"),
                notes=str(entry.get("notes", acc)),
            )
            records.append(
                {
                    "accession": acc,
                    "file": str(entry["file"]),
                    "url": str(entry["url"]),
                    "local_path": rel_path,
                    "sha256": rec.sha256,
                    "bytes": rec.size_bytes,
                }
            )
        manifest_path.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
        return manifest_path

    if manifest_path.exists():
        return manifest_path

    with httpx.Client(
        headers={"User-Agent": fetcher.user_agent},
        follow_redirects=True,
        timeout=30.0,
    ) as client:
        r_es = client.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={
                "db": "gds",
                "term": (
                    '"Arabidopsis thaliana"[Organism] AND bed[Supplementary Files] '
                    'AND gse[Entry Type] AND ("2011"[PDAT] : "2025"[PDAT])'
                ),
                "retmax": 250,
                "retmode": "json",
            },
        )
        r_es.raise_for_status()
        ids = r_es.json()["esearchresult"]["idlist"]

        summaries: list[dict[str, Any]] = []
        for i in range(0, len(ids), 100):
            chunk = ",".join(ids[i : i + 100])
            time.sleep(0.5)
            r_sum = client.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "gds", "id": chunk, "retmode": "json"},
            )
            r_sum.raise_for_status()
            res = r_sum.json().get("result", {})
            for uid in ids[i : i + 100]:
                if uid in res:
                    summaries.append(res[uid])

        rng = np.random.default_rng(seed)
        order = rng.permutation(len(summaries))
        downloaded_beds: list[dict[str, Any]] = []

        for idx in order:
            if len(downloaded_beds) >= target_count:
                break
            s = summaries[int(idx)]
            acc = str(s.get("accession") or "")
            ftplink = str(s.get("ftplink") or "")
            title = f"{s.get('title') or ''} {s.get('summary') or ''}"
            if re.search(r"Col-CEN|Col-CC|TAIR12", title, re.IGNORECASE):
                continue
            if not acc.startswith("GSE") or not ftplink:
                continue
            https_suppl = (
                ftplink.replace(
                    "ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/"
                ).rstrip("/")
                + "/suppl/"
            )
            time.sleep(0.4)
            try:
                r_dir = client.get(https_suppl)
                if r_dir.status_code != 200:
                    continue
                bed_files = re.findall(r'href="([^"]+\.bed\.gz)"', r_dir.text, re.IGNORECASE)
                if not bed_files:
                    continue
                bf = sorted(bed_files)[0]
                file_url = https_suppl + bf
                r_head = client.head(file_url)
                sz = int(r_head.headers.get("content-length") or 0)
                if sz <= 0 or sz > 15_000_000:
                    continue
                rel_dest = f"data/raw/geo/{acc}__{bf}"
                rec = fetcher.download(
                    source_id=f"geo_{acc}",
                    url=file_url,
                    dest=repo_root / rel_dest,
                    license_or_terms="NCBI GEO public deposit",
                    notes=f"{acc} ({s.get('pdat', '')})",
                )
                downloaded_beds.append(
                    {
                        "accession": acc,
                        "file": bf,
                        "url": file_url,
                        "local_path": rel_dest,
                        "sha256": rec.sha256,
                        "bytes": rec.size_bytes,
                    }
                )
            except Exception:
                continue

    manifest_path.write_text(json.dumps(downloaded_beds, indent=2) + "\n", encoding="utf-8")
    return manifest_path
