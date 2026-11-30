"""Polite, provenance-logged HTTP fetcher with SHA-256 verification and caching."""

from __future__ import annotations

import hashlib
import json
import time
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path

import httpx

DEFAULT_USER_AGENT = "tair12audit/0.1 (reproducible academic research; rate-limited)"


@dataclass(frozen=True)
class ProvenanceRecord:
    """Single download or access-check audit entry."""

    source_id: str
    url: str
    final_url: str
    accessed_at: str
    http_status: int
    size_bytes: int
    sha256: str | None
    local_path: str | None
    license_or_terms: str
    cached: bool
    notes: str = ""


def sha256_file(path: Path) -> str:
    """Compute hex SHA-256 digest of a file on disk."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def append_provenance(log_path: Path, record: ProvenanceRecord) -> None:
    """Append one provenance JSON line with repo-relative local_path."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    row = asdict(record)
    lp = row.get("local_path")
    if lp:
        try:
            root = log_path.resolve().parent.parent
            row["local_path"] = str(Path(lp).resolve().relative_to(root))
        except ValueError:
            pass
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row, sort_keys=True) + "\n")


class PoliteFetcher:
    """Rate-limited HTTP client logging all downloads to provenance.jsonl."""

    def __init__(
        self,
        provenance_log: Path,
        user_agent: str = DEFAULT_USER_AGENT,
        min_interval_seconds: float = 1.0,
        timeout_seconds: float = 60.0,
    ) -> None:
        self.provenance_log = provenance_log
        self.user_agent = user_agent
        self.min_interval_seconds = min_interval_seconds
        self.timeout_seconds = timeout_seconds
        self._last_request_ts = 0.0

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_request_ts
        if elapsed < self.min_interval_seconds:
            time.sleep(self.min_interval_seconds - elapsed)
        self._last_request_ts = time.monotonic()

    def probe_url(
        self,
        source_id: str,
        url: str,
        license_or_terms: str,
        notes: str = "",
    ) -> ProvenanceRecord:
        """Issue a lightweight HEAD/GET access check without saving body."""
        self._throttle()
        now = datetime.now(UTC).isoformat()
        headers = {"User-Agent": self.user_agent}
        with httpx.Client(
            headers=headers,
            follow_redirects=True,
            timeout=self.timeout_seconds,
        ) as client:
            resp = client.head(url)
            if resp.status_code == 405:
                resp = client.get(url)
            cl = int(resp.headers.get("content-length") or len(resp.content))
            rec = ProvenanceRecord(
                source_id=source_id,
                url=url,
                final_url=str(resp.url),
                accessed_at=now,
                http_status=resp.status_code,
                size_bytes=cl,
                sha256=None,
                local_path=None,
                license_or_terms=license_or_terms,
                cached=False,
                notes=notes,
            )
            append_provenance(self.provenance_log, rec)
            return rec

    def download(
        self,
        source_id: str,
        url: str,
        dest: Path,
        license_or_terms: str,
        expected_sha256: str | None = None,
        notes: str = "",
    ) -> ProvenanceRecord:
        """Download URL to dest if not cached, verify optional SHA-256, and log provenance."""
        dest.parent.mkdir(parents=True, exist_ok=True)
        now = datetime.now(UTC).isoformat()

        if dest.exists() and dest.stat().st_size > 0:
            digest = sha256_file(dest)
            if expected_sha256 and digest != expected_sha256:
                raise ValueError(
                    f"Cached file {dest} SHA-256 mismatch: expected {expected_sha256}, got {digest}"
                )
            rec = ProvenanceRecord(
                source_id=source_id,
                url=url,
                final_url=url,
                accessed_at=now,
                http_status=200,
                size_bytes=dest.stat().st_size,
                sha256=digest,
                local_path=str(dest),
                license_or_terms=license_or_terms,
                cached=True,
                notes=notes,
            )
            append_provenance(self.provenance_log, rec)
            return rec

        self._throttle()
        headers = {"User-Agent": self.user_agent}
        digest_calc = hashlib.sha256()
        total_bytes = 0
        tmp_path = dest.with_suffix(dest.suffix + ".part")

        with httpx.Client(
            headers=headers,
            follow_redirects=True,
            timeout=self.timeout_seconds,
        ) as client:
            with client.stream("GET", url) as resp:
                status = resp.status_code
                final_url = str(resp.url)
                if status != 200:
                    rec = ProvenanceRecord(
                        source_id=source_id,
                        url=url,
                        final_url=final_url,
                        accessed_at=now,
                        http_status=status,
                        size_bytes=0,
                        sha256=None,
                        local_path=None,
                        license_or_terms=license_or_terms,
                        cached=False,
                        notes=f"Download failed with HTTP {status}. {notes}".strip(),
                    )
                    append_provenance(self.provenance_log, rec)
                    raise RuntimeError(f"HTTP {status} fetching {url}")

                with tmp_path.open("wb") as fh:
                    for chunk in resp.iter_bytes(chunk_size=512 * 1024):
                        fh.write(chunk)
                        digest_calc.update(chunk)
                        total_bytes += len(chunk)

        digest = digest_calc.hexdigest()
        if expected_sha256 and digest != expected_sha256:
            tmp_path.unlink(missing_ok=True)
            raise ValueError(
                f"Downloaded {url} SHA-256 mismatch: expected {expected_sha256}, got {digest}"
            )

        tmp_path.replace(dest)
        rec = ProvenanceRecord(
            source_id=source_id,
            url=url,
            final_url=final_url,
            accessed_at=now,
            http_status=200,
            size_bytes=total_bytes,
            sha256=digest,
            local_path=str(dest),
            license_or_terms=license_or_terms,
            cached=False,
            notes=notes,
        )
        append_provenance(self.provenance_log, rec)
        return rec
