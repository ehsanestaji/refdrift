"""Unit tests for the Zenodo package stager: the licence files travel with the data."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from tair12audit.plantgraph_export import DATA_RELEASE
from tair12audit.zenodo import PACKAGE_FILES, stage_zenodo_package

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
    # 1.0.2 added the licence notice, 1.0.3 the description and 1.0.4 the list-type coding sheet;
    # the data and the index's release label stay 1.0.1.
    pkg_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])

    metadata = json.loads((pkg_dir / "ZENODO_METADATA.json").read_text(encoding="utf-8"))
    assert metadata["version"] == "refdrift-tair12-1.0.4"
    assert DATA_RELEASE == "refdrift-tair12-1.0.1"


def test_licence_notice_names_both_licences_and_credits_tair() -> None:
    notice = (REPO_ROOT / "LICENSES.md").read_text(encoding="utf-8")
    assert "MIT" in notice
    assert "CC BY 4.0" in notice
    assert "https://creativecommons.org/licenses/by/4.0/" in notice
    assert "TAIR12_name_moved_loci.tsv" in notice
    assert TAIR_TERMS_URL in notice
    assert "doi:10.1093/genetics/iyaf248" in notice


def test_metadata_carries_the_description(tmp_path: Path) -> None:
    pkg_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])
    sums = _sums(pkg_dir)

    metadata = json.loads((pkg_dir / "ZENODO_METADATA.json").read_text(encoding="utf-8"))
    description = metadata["description"]
    assert description.startswith("<p>")
    assert "{" not in description and "}" not in description  # every placeholder filled in
    assert "refdrift-tair12-1.0.4" in description  # the package and the tag that builds it
    assert DATA_RELEASE in description
    assert "CC BY 4.0" in description
    assert "doi:10.1093/genetics/iyaf248" in description
    assert not re.search(r"\bAI\b", description)  # no AI lookup claimed (TAIR is fine)
    # the metadata, description included, is covered by the checksums
    shipped = (pkg_dir / "ZENODO_METADATA.json").read_bytes()
    assert sums["ZENODO_METADATA.json"] == hashlib.sha256(shipped).hexdigest()


def test_description_names_only_files_the_package_ships(tmp_path: Path) -> None:
    metadata_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])
    description = json.loads((metadata_dir / "ZENODO_METADATA.json").read_text("utf-8"))[
        "description"
    ]
    shipped = {dst for _src, dst in PACKAGE_FILES} | {"SHA256SUMS.txt"}
    folders = {dst.split("/")[0] + "/" for dst in shipped if "/" in dst}

    named = re.findall(r"<code>([^<]+)</code>", description)
    paths = [n for n in named if "/" in n or n == "SHA256SUMS.txt"]
    assert paths, "the description names the package's files"
    for path in paths:
        assert path in shipped or path in folders, path


def test_readme_names_only_the_web_page() -> None:
    # README.md ships in the package; it describes the PlantGraph page and claims no AI lookup.
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    assert "https://plantgraph.se/tair12" in readme
    assert "AI-assisted" not in readme


def test_readme_names_the_zenodo_dois() -> None:
    # The all-versions DOI resolves to the newest package; the paper cites the 1.0.4 version DOI.
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    assert "https://doi.org/10.5281/zenodo.24868010" in readme
    assert "https://doi.org/10.5281/zenodo.24868011" in readme


def test_package_ships_the_list_type_coding_sheet(tmp_path: Path) -> None:
    # The paper (Supplementary Note 1) says the 100-list coding sheet is in the Zenodo archive.
    sheet = tmp_path / "data" / "derived" / "a1" / "list_type_coding_sheet_100.tsv"
    sheet.parent.mkdir(parents=True)
    sheet.write_text("paper_id\theuristic_category\tcoder_EE\tcoder_JFM\n", encoding="utf-8")

    pkg_dir = Path(stage_zenodo_package(tmp_path)["package_dir"])

    shipped = (pkg_dir / "tables" / "list_type_coding_sheet_100.tsv").read_bytes()
    assert shipped == sheet.read_bytes()
    sums = _sums(pkg_dir)
    assert sums["tables/list_type_coding_sheet_100.tsv"] == hashlib.sha256(shipped).hexdigest()
    description = json.loads((pkg_dir / "ZENODO_METADATA.json").read_text("utf-8"))["description"]
    assert "<code>tables/list_type_coding_sheet_100.tsv</code>" in description
