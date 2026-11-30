from pathlib import Path

from tair12audit.consequence import Transcript
from tair12audit.history import A0Map, LocusModel, LocusStatus
from tair12audit.liftcheck import ChainIndex
from tair12audit.proteins_splits import (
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
    dec = decompose_retired_and_splits_merges(a0, a11, t12, chain, {"1": [(2000, 2500)]})
    assert dec["putative_split_loci"] == 1
    assert dec["retired_decomposition"]["retyped_to_at_te_locus"] == 1
    assert dec["retired_decomposition"]["unannotated_on_colcc"] == 1
