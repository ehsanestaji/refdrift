"""Offline unit tests for PAF -> UCSC .chain conversion and pyliftover compatibility."""

from __future__ import annotations

from pathlib import Path

from pyliftover import LiftOver

from tair12audit.chain import (
    normalize_nuclear_chrom,
    paf_cigar_to_chain_blocks,
    paf_line_to_chain_record,
    write_chain_variants,
)


def test_normalize_nuclear_chrom_aliases() -> None:
    assert normalize_nuclear_chrom("Chr1") == "1"
    assert normalize_nuclear_chrom("chr4") == "4"
    assert normalize_nuclear_chrom("NC_003075.7") == "4"
    assert normalize_nuclear_chrom("CP116283.2") == "4"
    assert normalize_nuclear_chrom("OZ408686.1") == "4"
    assert normalize_nuclear_chrom("ChrC") is None
    assert normalize_nuclear_chrom("NC_037304.1") is None


def test_cigar_to_chain_blocks_and_pyliftover_forward_and_reverse(tmp_path: Path) -> None:
    # Forward alignment on chr1: 100M, 5D (deleted in Col-CC), 200M, 10I (inserted in Col-CC), 150M
    # sum_t = 100 + 5 + 200 + 150 = 455; sum_q = 100 + 200 + 10 + 150 = 460
    blocks = paf_cigar_to_chain_blocks("100M5D200M10I150M")
    assert blocks == [(100, 5, 0), (200, 0, 10), (150, 0, 0)]

    paf_fwd = "\t".join(
        [
            "OZ408683.1",
            "2000",
            "500",
            "960",
            "+",
            "NC_003070.9",
            "1500",
            "100",
            "555",
            "450",
            "465",
            "60",
            "tp:A:P",
            "cg:Z:100M5D200M10I150M",
        ]
    )
    rec_fwd = paf_line_to_chain_record(paf_fwd, chain_id=1, min_alen=100)
    assert rec_fwd is not None

    # Reverse-strand inversion on chr2: q_size=1000, fwd [200, 500) -> rc [500, 800), t [50, 350)
    paf_rev = "\t".join(
        [
            "OZ408684.1",
            "1000",
            "200",
            "500",
            "-",
            "NC_003071.7",
            "1000",
            "50",
            "350",
            "300",
            "300",
            "60",
            "tp:A:P",
            "cg:Z:300M",
        ]
    )
    rec_rev = paf_line_to_chain_record(paf_rev, chain_id=2, min_alen=100)
    assert rec_rev is not None
    assert (rec_rev.q_start, rec_rev.q_end) == (500, 800)

    paths = write_chain_variants([rec_fwd, rec_rev], tmp_path)
    lo = LiftOver(paths["num"])

    # t=100 -> q=500 (+); t=202 (inside 5D deletion [200, 205)) -> unmapped []
    assert lo.convert_coordinate("1", 100) == [("1", 500, "+", 450)]
    assert lo.convert_coordinate("1", 202) == []
    # After 5D deletion: t=205 -> q=600; after 200M + 10I: t=405 -> q=810
    assert lo.convert_coordinate("1", 205) == [("1", 600, "+", 450)]
    assert lo.convert_coordinate("1", 405) == [("1", 810, "+", 450)]

    # Reverse strand: t=50 -> first base of rc [500, 800), forward q = 1000 - 1 - 500 = 499 ('-')
    assert lo.convert_coordinate("2", 50) == [("2", 499, "-", 300)]
    assert lo.convert_coordinate("2", 349) == [("2", 200, "-", 300)]
