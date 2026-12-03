"""Unit tests for plantgraph.se lookup index and chatbot tool export."""

from __future__ import annotations

import importlib.util
from pathlib import Path

from tair12audit.plantgraph_export import export_plantgraph_module


def test_export_plantgraph_and_chatbot_lookup(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.tsv"
    s1.write_text(
        "\t".join(
            [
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
            ]
        )
        + "\n"
        + "\t".join(
            [
                "AT1G01010",
                "NAC001",
                "model_changed",
                "utr_or_isoform_only",
                "protein_coding",
                "protein_coding",
                "Chr1",
                "3631",
                "5899",
                "+",
                "Chr1",
                "3631",
                "5899",
                "+",
                "0",
                "12",
                "identical_isoform_proteome",
                "",
                "Keep AGI",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "pg"
    stats = export_plantgraph_module(s1, out_dir)
    assert stats == {"total_loci": 1, "indexed_symbols": 1}
    assert (out_dir / "index.html").is_file()
    assert (out_dir / "tool_schema.json").is_file()

    spec = importlib.util.spec_from_file_location("pg_tool", out_dir / "plantgraph_chatbot_tool.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    res_agi = mod.lookup_arabidopsis_tair12_transition(
        ["AT1G01010.1"], out_dir / "tair12_agi_lookup_index.json.gz"
    )
    assert res_agi["results"][0]["s"] == "NAC001"
    res_sym = mod.lookup_arabidopsis_tair12_transition(
        ["nac001"], out_dir / "tair12_agi_lookup_index.json.gz"
    )
    assert res_sym["results"][0]["matched_agi"] == "AT1G01010"
