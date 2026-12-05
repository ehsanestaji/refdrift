"""Unit tests for the Araport11 -> TAIR12 lookup index export (data only)."""

from __future__ import annotations

import gzip
import hashlib
import json
import re
from pathlib import Path

from tair12audit.plantgraph_export import DATA_RELEASE, export_lookup_index, write_readme_deploy

S1_HEADER = [
    "agi_id",
    "gene_symbol",
    "transition_class",
    "model_change_subtype",
    "araport11_biotype",
    "tair12_biotype",
    "araport11_chr",
    "araport11_start",
    "araport11_end",
    "araport11_strand",
    "tair12_colcc_chr",
    "tair12_colcc_start",
    "tair12_colcc_end",
    "tair12_strand",
    "lifted_tss_shift_bp",
    "lifted_tes_shift_bp",
    "protein_conservation",
    "replacement_or_colcc_overlap",
    "recommended_action",
    "retired_fate",
    "colcc_overlap_targets",
    "lifted_tss_shift_signed_bp",
    "lifted_tes_shift_signed_bp",
    "tair12_opposite_strand_overlap_agis",
    "araport11_opposite_strand_overlap_agis",
    "araport11_gene_symbol",
    "araport11_gene_synonyms",
    "tair12_moved_gene_kind",
]


def _row(**kw: str) -> list[str]:
    return [kw.get(col, "") for col in S1_HEADER]


def _write_s1(path: Path) -> None:
    rows = [
        _row(
            agi_id="AT1G01010",
            gene_symbol="NAC001",
            transition_class="model_changed",
            lifted_tss_shift_bp="0",
            lifted_tes_shift_bp="12",
            lifted_tss_shift_signed_bp="0",
            lifted_tes_shift_signed_bp="-12",
            tair12_opposite_strand_overlap_agis="AT1G01015",
            araport11_gene_symbol="NAC001",
            araport11_gene_synonyms=(
                "ANAC001|NAC domain containing protein 1|T25K16.1|2|''COLD|INOSITOL(1|"
                "6-BISPHOSPHATASE|4)-DIENOYL-|14-3-3EPSILON|EIF(ISO)4E"
            ),
            recommended_action="Keep AGI",
        ),
        _row(
            agi_id="AT1G01020",
            gene_symbol="ARV1",
            transition_class="model_changed",
            araport11_gene_symbol="ARV1_OLD",
            araport11_gene_synonyms="ANAC001",
            recommended_action="AGI now names a different gene",
            tair12_moved_gene_kind="neighbour_swap",
        ),
        _row(
            agi_id="AT1G29418",
            transition_class="retired",
            retired_fate="overlaps_preexisting_loci_only",
            colcc_overlap_targets="AT1G06243,AT1G06247",
            replacement_or_colcc_overlap="AT1G06243,AT1G06247",
            recommended_action="Drop obsolete AGI",
        ),
    ]
    path.write_text("\n".join("\t".join(r) for r in [S1_HEADER, *rows]) + "\n", encoding="utf-8")


def test_export_lookup_index(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.tsv"
    _write_s1(s1)
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text(
        "agi\tlegacy_origin\nAT4G22753\tretired_in_araport11_from_tair10\n", encoding="utf-8"
    )
    out_dir = tmp_path / "pg"
    stats = export_lookup_index(s1, out_dir, legacy_tsv=legacy, git_commit="abc123")
    assert stats == {
        "total_loci": 3,
        "indexed_symbols": 3,
        "indexed_aliases": 4,
        "legacy_agis": 1,
    }
    # data only: the lookup page is PlantGraph's own
    assert sorted(p.name for p in out_dir.iterdir()) == [
        "README_DEPLOY.md",
        "tair12_agi_lookup_index.json",
        "tair12_agi_lookup_index.json.gz",
        "tair12_legacy_absent_agis.tsv",
    ]
    assert "https://plantgraph.se/tair12" in (out_dir / "README_DEPLOY.md").read_text("utf-8")

    idx = json.loads((out_dir / "tair12_agi_lookup_index.json").read_text(encoding="utf-8"))
    assert idx["data_release"] == DATA_RELEASE
    assert idx["source_annotation"] == "GCA_978657495.1"
    assert idx["git_commit"] == "abc123"
    assert idx["s1_sha256"] == hashlib.sha256(s1.read_bytes()).hexdigest()
    assert not any(k.startswith("TAIR12_") for k in idx["symbols"])
    assert idx["loci"]["AT1G01010"]["sdtes"] == -12
    assert idx["loci"]["AT1G01010"]["o12"] == ["AT1G01015"]
    assert idx["loci"]["AT1G29418"]["fate"] == "overlaps_preexisting_loci_only"
    assert idx["loci"]["AT1G29418"]["cot"] == ["AT1G06243", "AT1G06247"]
    assert "cot" not in idx["loci"]["AT1G01010"]
    # multi-word synonyms are not indexed (lookup pages split queries on whitespace)
    assert "NAC DOMAIN CONTAINING PROTEIN 1" not in idx["aliases"]

    gz = out_dir / "tair12_agi_lookup_index.json.gz"
    with gzip.open(gz, "rt", encoding="utf-8") as fh:
        assert json.load(fh) == idx

    assert idx["loci"]["AT1G01020"]["mv"] == "neighbour_swap"
    assert "mv" not in idx["loci"]["AT1G01010"]
    assert idx["symbols"]["NAC001"] == ["AT1G01010"]
    assert idx["symbols"]["ARV1_OLD"] == ["AT1G01020"]
    assert idx["aliases"]["ANAC001"] == ["AT1G01010", "AT1G01020"]  # every candidate kept
    assert "T25K16.1" in idx["aliases"]
    # pieces of comma-split RefSeq phrases are not aliases; real one-word names stay
    for frag in ("2", "''COLD", "INOSITOL(1", "6-BISPHOSPHATASE", "4)-DIENOYL-"):
        assert frag not in idx["aliases"]
    assert "14-3-3EPSILON" in idx["aliases"] and "EIF(ISO)4E" in idx["aliases"]
    assert idx["legacy"] == {"AT4G22753": "retired_in_araport11_from_tair10"}


def test_repaired_symbol_keeps_the_insdc_text_searchable(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.tsv"
    rows = [
        _row(agi_id="AT4G16130", gene_symbol="ARA1", araport11_gene_symbol="ARA1"),
        _row(agi_id="AT1G06400", gene_symbol="ARA-2", araport11_gene_symbol="ARA-2"),
        _row(agi_id="AT1G05200", gene_symbol="GLR3.4", araport11_gene_symbol="GLR3.4"),
    ]
    s1.write_text("\n".join("\t".join(r) for r in [S1_HEADER, *rows]) + "\n", encoding="utf-8")
    plain, repaired = tmp_path / "plain", tmp_path / "repaired"
    export_lookup_index(s1, plain, git_commit="abc123")
    export_lookup_index(
        s1,
        repaired,
        git_commit="abc123",
        insdc_symbols={"AT4G16130": "ARA 1.00", "AT1G06400": "-ARA 2.00"},
    )
    a = json.loads((plain / "tair12_agi_lookup_index.json").read_text(encoding="utf-8"))
    b = json.loads((repaired / "tair12_agi_lookup_index.json").read_text(encoding="utf-8"))
    assert b["loci"]["AT4G16130"]["s"] == "ARA1"
    assert b["symbols"]["ARA1"] == ["AT4G16130"]
    assert b["symbols"]["ARA 1.00"] == ["AT4G16130"]  # TAIR's own text still resolves
    assert b["symbols"]["-ARA 2.00"] == ["AT1G06400"]
    assert b["symbols"]["GLR3.4"] == ["AT1G05200"]
    # the field contract is unchanged: same keys everywhere, only two extra symbol entries
    assert b.keys() == a.keys() and b["loci"] == a["loci"] and b["aliases"] == a["aliases"]
    assert set(b["symbols"]) - set(a["symbols"]) == {"ARA 1.00", "-ARA 2.00"}
    readme = (repaired / "README_DEPLOY.md").read_text(encoding="utf-8")
    assert "2 INSDC symbols written as '<name> <n>.00'" in readme
    assert "original text stays searchable" in readme


def test_export_is_byte_reproducible(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.tsv"
    _write_s1(s1)
    digests = []
    for name in ("a", "b"):
        out = tmp_path / name
        export_lookup_index(s1, out, git_commit="abc123")
        digests.append(
            [
                hashlib.sha256((out / f).read_bytes()).hexdigest()
                for f in ("tair12_agi_lookup_index.json", "tair12_agi_lookup_index.json.gz")
            ]
        )
    assert digests[0] == digests[1]


def test_readme_deploy_names_only_the_web_page(tmp_path: Path) -> None:
    # The README ships in the Zenodo package: it names the PlantGraph page, and no AI lookup.
    write_readme_deploy(tmp_path, repaired=235)

    text = (tmp_path / "README_DEPLOY.md").read_text(encoding="utf-8")
    assert "https://plantgraph.se/tair12" in text
    assert not re.search(r"\bAI\b", text)  # no AI lookup claimed (TAIR is fine)
    assert text.startswith(f"# Araport11 -> TAIR12 locus lookup index ({DATA_RELEASE})")
    assert "235 INSDC symbols" in text


def test_export_writes_the_same_readme_as_write_readme_deploy(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.tsv"
    _write_s1(s1)
    export_lookup_index(
        s1, tmp_path / "pg", git_commit="abc123", insdc_symbols={"AT1G01010": "X 1.00"}
    )
    write_readme_deploy(tmp_path / "alone", repaired=1)

    assert (tmp_path / "pg" / "README_DEPLOY.md").read_bytes() == (
        tmp_path / "alone" / "README_DEPLOY.md"
    ).read_bytes()
