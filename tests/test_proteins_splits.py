from pathlib import Path

from tair12audit.consequence import Transcript
from tair12audit.history import A0Map, LocusModel, LocusStatus
from tair12audit.liftcheck import ChainIndex
from tair12audit.proteins_splits import (
    classify_retired_fates,
    compare_retained_proteomes,
    decompose_retired_and_splits_merges,
    translate_locus_proteomes,
)


def test_translate_and_compare_retained_proteomes() -> None:
    # AT1G00010: identical protein (ATG GCT TAA -> MA) despite UTR difference
    # AT1G00020: two isoforms in A11 (MA, MV), pruned to one (MA) in T12 -> shared exact protein
    # AT1G00030: altered protein (MA -> MT)
    # AT1G00040: demoted to non-coding (no CDS in T12)
    seq_a11 = "NNATGGCTTAANNATGGTTTAANNATGGCTTAANNATGGCTTAANN"
    seq_t12 = "ATGGCTTAANNATGGCTTAANNATGACTTAANN"
    tx_a11 = {
        "1": [
            Transcript("AT1G00010", "+", [(1, 12)], [(3, 11)]),
            Transcript("AT1G00020", "+", [(14, 22)], [(14, 22)]),
            Transcript("AT1G00020", "+", [(25, 33)], [(25, 33)]),
            Transcript("AT1G00030", "+", [(25, 33)], [(25, 33)]),
            Transcript("AT1G00040", "+", [(36, 44)], [(36, 44)]),
        ]
    }
    tx_t12 = {
        "1": [
            Transcript("AT1G00010", "+", [(1, 9)], [(1, 9)]),
            Transcript("AT1G00020", "+", [(12, 20)], [(12, 20)]),
            Transcript("AT1G00030", "+", [(23, 31)], [(23, 31)]),
        ]
    }
    pa = translate_locus_proteomes(tx_a11, {"1": seq_a11})
    pt = translate_locus_proteomes(tx_t12, {"1": seq_t12})
    a0 = A0Map(
        araport11_statuses={
            "AT1G00010": LocusStatus(
                "AT1G00010", "model_changed", "protein_coding", "protein_coding"
            ),
            "AT1G00020": LocusStatus(
                "AT1G00020", "model_changed", "protein_coding", "protein_coding"
            ),
            "AT1G00030": LocusStatus(
                "AT1G00030", "model_changed", "protein_coding", "protein_coding"
            ),
            "AT1G00040": LocusStatus("AT1G00040", "model_changed", "protein_coding", "ncRNA"),
        },
        new_in_tair12={},
        historical_extra={},
        has_direct_locushistory=False,
    )
    res = compare_retained_proteomes(a0, pa, pt)
    assert res["retained_protein_coding_total"] == 4
    assert res["identical_isoform_proteome"]["successes"] == 1
    assert res["at_least_one_exact_protein_preserved"]["successes"] == 2
    assert res["all_isoform_proteins_altered"]["successes"] == 1
    assert res["demoted_noncoding_or_pseudogene"]["successes"] == 1


def test_decompose_retired_splits_merges_and_te(tmp_path: Path) -> None:
    chain_p = tmp_path / "toy.chain"
    chain_p.write_text(
        "chain 1000 1 10000 + 0 10000 1 10000 + 0 10000 1\n10000\n\n", encoding="utf-8"
    )
    chain = ChainIndex(chain_p)
    a0 = A0Map(
        araport11_statuses={
            "AT1G00010": LocusStatus("AT1G00010", "retired", "protein_coding", None),
            "AT1G00020": LocusStatus("AT1G00020", "retired", "pseudogene_or_te", None),
            "AT1G00030": LocusStatus("AT1G00030", "retired", "ncRNA", None),
        },
        new_in_tair12={"AT1G90010": "protein_coding", "AT1G90020": "protein_coding"},
        historical_extra={},
        has_direct_locushistory=False,
    )
    a11 = {
        "AT1G00010": LocusModel("AT1G00010", "1", 101, 900, "+", "protein_coding", [], []),
        "AT1G00020": LocusModel("AT1G00020", "1", 2001, 2500, "+", "pseudogene_or_te", [], []),
        "AT1G00030": LocusModel("AT1G00030", "1", 4001, 4500, "+", "ncRNA", [], []),
    }
    t12 = {
        "AT1G90010": LocusModel("AT1G90010", "1", 101, 450, "+", "protein_coding", [], []),
        "AT1G90020": LocusModel("AT1G90020", "1", 501, 900, "+", "protein_coding", [], []),
    }
    dec = decompose_retired_and_splits_merges(
        a0, a11, t12, chain, {"1": [(2000, 2500, "AT1TE00001")]}
    )
    assert dec["putative_split_loci"] == 1
    assert dec["retired_decomposition"]["retyped_to_at_te_locus"] == 1
    assert dec["retired_decomposition"]["unannotated_on_colcc"] == 1


def test_retired_fate_requires_new_tair12_loci_for_a_split(tmp_path: Path) -> None:
    """A retired span over loci that already existed in Araport11 is not a split."""
    chain_p = tmp_path / "toy.chain"
    chain_p.write_text(
        "chain 1000 1 10000 + 0 10000 1 10000 + 0 10000 1\n10000\n\n", encoding="utf-8"
    )
    chain = ChainIndex(chain_p)
    a11 = {
        # retired host span (like AT1G29418) holding two pre-existing small genes
        "AT1G00100": LocusModel("AT1G00100", "1", 1001, 1700, "+", "protein_coding", [], []),
        "AT1G00101": LocusModel("AT1G00101", "1", 1001, 1080, "+", "ncRNA", [], []),
        "AT1G00102": LocusModel("AT1G00102", "1", 1120, 1200, "+", "ncRNA", [], []),
        # retired locus overlapping one new and one pre-existing TAIR12 gene
        "AT1G00200": LocusModel("AT1G00200", "1", 3001, 4000, "+", "protein_coding", [], []),
        "AT1G00201": LocusModel("AT1G00201", "1", 3001, 3100, "+", "ncRNA", [], []),
        # retired locus replaced by two new loci
        "AT1G00300": LocusModel("AT1G00300", "1", 5001, 6000, "+", "protein_coding", [], []),
        # retired locus with nothing on Col-CC.v2
        "AT1G00400": LocusModel("AT1G00400", "1", 7001, 7300, "+", "ncRNA", [], []),
        # retired locus now a TE
        "AT1G00500": LocusModel("AT1G00500", "1", 8001, 8400, "+", "pseudogene_or_te", [], []),
    }
    t12 = {
        "AT1G00101": LocusModel("AT1G00101", "1", 1001, 1080, "+", "ncRNA", [], []),
        "AT1G00102": LocusModel("AT1G00102", "1", 1120, 1200, "+", "ncRNA", [], []),
        "AT1G00201": LocusModel("AT1G00201", "1", 3001, 3100, "+", "ncRNA", [], []),
        "AT1G90200": LocusModel("AT1G90200", "1", 3200, 4000, "+", "protein_coding", [], []),
        "AT1G90301": LocusModel("AT1G90301", "1", 5001, 5500, "+", "protein_coding", [], []),
        "AT1G90302": LocusModel("AT1G90302", "1", 5501, 6000, "+", "protein_coding", [], []),
    }
    retired = ["AT1G00100", "AT1G00200", "AT1G00300", "AT1G00400", "AT1G00500"]
    te = {"1": [(8000, 8400, "AT1TE00010")]}
    fates = classify_retired_fates(retired, a11, t12, chain, te)
    assert fates["AT1G00100"] == ("overlaps_preexisting_loci_only", ("AT1G00101", "AT1G00102"))
    assert fates["AT1G00200"] == ("overlaps_new_tair12_locus", ("AT1G00201", "AT1G90200"))
    assert fates["AT1G00300"] == ("split_candidate", ("AT1G90301", "AT1G90302"))
    assert fates["AT1G00400"] == ("unannotated_on_colcc", ())
    assert fates["AT1G00500"] == ("retyped_to_at_te_locus", ("AT1TE00010",))

    a0 = A0Map(
        araport11_statuses={
            agi: LocusStatus(agi, "retired" if agi in retired else "unchanged", m.biotype, None)
            for agi, m in a11.items()
        },
        new_in_tair12={"AT1G90200": "protein_coding"},
        historical_extra={},
        has_direct_locushistory=False,
    )
    dec = decompose_retired_and_splits_merges(a0, a11, t12, chain, te)
    assert dec["putative_split_loci"] == 1
    assert dec["retired_overlapping_other_tair12_genes"] == 2
    assert dec["retired_decomposition"]["overlaps_preexisting_loci_only"] == 1
    assert dec["retired_decomposition"]["overlaps_new_tair12_locus"] == 1
    assert dec["split_candidates"][0]["araport11_agi"] == "AT1G00300"
