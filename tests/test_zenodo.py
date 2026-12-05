"""Unit tests for the Zenodo package stager: the licence files travel with the data."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from tair12audit.plantgraph_export import DATA_RELEASE
from tair12audit.zenodo import stage_zenodo_package

REPO_ROOT = Path(__file__).resolve().parents[1]
TAIR_TERMS_URL = "https://phoenixbioinformatics.atlassian.net/wiki/display/COM/TAIR+Terms+of+Use"


def _sums(pkg_dir: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in (pkg_dir / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, path = line.split(maxsplit=1)
        out[path] = digest
    return out


def test_package_ships_code_licence_and_licence_notice(tmp_path: Path) -> None:
    for name in ("LICENSE", "LICENSES.md", "README.md"):
        (tmp_path / name).write_text(f"{name} text\n", encoding="utf-8")

    pkg_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])

    sums = _sums(pkg_dir)
    for name in ("LICENSE", "LICENSES.md", "README.md"):
        shipped = (pkg_dir / name).read_bytes()
        assert shipped == (tmp_path / name).read_bytes(), name
        assert sums[name] == hashlib.sha256(shipped).hexdigest(), name


def test_package_label_is_separate_from_the_data_release(tmp_path: Path) -> None:
    # 1.0.2 only adds the licence notice; the data and the index's release label stay 1.0.1.
    pkg_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])

    metadata = json.loads((pkg_dir / "ZENODO_METADATA.json").read_text(encoding="utf-8"))
    assert metadata["version"] == "refdrift-tair12-1.0.2"
    assert DATA_RELEASE == "refdrift-tair12-1.0.1"


def test_licence_notice_names_both_licences_and_credits_tair() -> None:
    notice = (REPO_ROOT / "LICENSES.md").read_text(encoding="utf-8")
    assert "MIT" in notice
    assert "CC BY 4.0" in notice
    assert "https://creativecommons.org/licenses/by/4.0/" in notice
    assert "TAIR12_name_moved_loci.tsv" in notice
    assert TAIR_TERMS_URL in notice
    assert "doi:10.1093/genetics/iyaf248" in notice
