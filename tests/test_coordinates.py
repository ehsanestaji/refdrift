"""Offline unit tests for ChainIndex point/interval liftover and ambiguity detection."""

from __future__ import annotations

from pathlib import Path

from tair12audit.chain import paf_line_to_chain_record, write_chain_variants
from tair12audit.coordinates import ChainIndex, revcomp
from tair12audit.liftoff_eval import compare_liftoff_to_tair12


def test_chain_index_point_interval_and_ambiguity(tmp_path: Path) -> None:
    assert revcomp("GTACN") == "NGTAC"

    # Chain 1: unique forward block on chr1 [100, 300) -> [1100, 1300)
    paf1 = "\t".join(
        [
            "1",
            "5000",
            "1100",
            "1300",
            "+",
            "1",
            "5000",
            "100",
            "300",
            "200",
            "200",
            "60",
            "cg:Z:200M",
        ]
    )
    # Chain 2 & 3: duplicated block on chr2 [500, 700) -> [2000, 2200) and [3000, 3200)
    paf2 = "\t".join(
        [
            "2",
            "5000",
            "2000",
            "2200",
            "+",
            "2",
            "5000",
            "500",
            "700",
            "195",
            "200",
            "0",
            "cg:Z:200M",
        ]
    )
    paf3 = "\t".join(
        [
            "2",
            "5000",
            "3000",
            "3200",
            "-",
            "2",
            "5000",
            "500",
            "700",
            "190",
            "200",
            "0",
            "cg:Z:200M",
        ]
    )
    recs = [
        paf_line_to_chain_record(paf1, 1, min_alen=50),
        paf_line_to_chain_record(paf2, 2, min_alen=50),
        paf_line_to_chain_record(paf3, 3, min_alen=50),
    ]
    valid_recs = [r for r in recs if r is not None]
    paths = write_chain_variants(valid_recs, tmp_path)

    idx = ChainIndex(Path(paths["num"]))
    assert idx.lift_point("1", 150) == ("unique", ("1", 1150, "+"))
    assert idx.lift_point("1", 50) == ("unlifted", None)
    assert idx.lift_point("2", 550) == ("ambiguous", None)

    assert idx.lift_interval("1", 120, 180, "+") == ("unique", ("1", 1120, 1180, "+"))
    assert idx.lift_interval("2", 520, 620, "+") == ("ambiguous", None)
    assert idx.lift_interval("1", 50, 90, "+") == ("unlifted", None)


def test_liftoff_model_comparator(tmp_path: Path) -> None:
    tair12_gff = tmp_path / "tair12.gff3"
    tair12_gff.write_text(
        "\n".join(
            [
                "Chr1\tTAIR12\tgene\t101\t300\t.\t+\t.\tID=g1;locus_tag=AT1G01010",
                "Chr1\tTAIR12\tmRNA\t101\t300\t.\t+\t.\tID=m1;Parent=g1",
                "Chr1\tTAIR12\tCDS\t121\t280\t.\t+\t0\tID=c1;Parent=m1",
                "Chr2\tTAIR12\tgene\t501\t700\t.\t-\t.\tID=g2;locus_tag=AT2G01020",
                "Chr2\tTAIR12\tmRNA\t501\t700\t.\t-\t.\tID=m2;Parent=g2",
                "Chr2\tTAIR12\tCDS\t521\t680\t.\t-\t0\tID=c2;Parent=m2",
                "Chr3\tTAIR12\tgene\t801\t950\t.\t+\t.\tID=g3;locus_tag=AT3G01030",
                "Chr3\tTAIR12\tmRNA\t801\t950\t.\t+\t.\tID=m3;Parent=g3",
                "Chr3\tTAIR12\tCDS\t811\t940\t.\t+\t0\tID=c3;Parent=m3",
                "Chr4\tTAIR12\tgene\t1001\t1200\t.\t+\t.\tID=g4;locus_tag=AT4G01040",
                "Chr4\tTAIR12\tmRNA\t1001\t1200\t.\t+\t.\tID=m4;Parent=g4",
                "Chr4\tTAIR12\tCDS\t1011\t1190\t.\t+\t0\tID=c4;Parent=m4",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    lifted_gff = tmp_path / "lifted.gff3"
    lifted_gff.write_text(
        "\n".join(
            [
                # AT1G01010: exact match
                "1\tLiftoff\tgene\t101\t300\t.\t+\t.\tID=g1;locus_tag=AT1G01010;extra_copy_number=0",
                "1\tLiftoff\tmRNA\t101\t300\t.\t+\t.\tID=m1;Parent=g1;extra_copy_number=0",
                "1\tLiftoff\tCDS\t121\t280\t.\t+\t0\tID=c1;Parent=m1;extra_copy_number=0",
                # AT2G01020: shifted CDS boundary -> lifted_failed_check
                "2\tLiftoff\tgene\t501\t700\t.\t-\t.\tID=g2;locus_tag=AT2G01020;extra_copy_number=0",
                "2\tLiftoff\tmRNA\t501\t700\t.\t-\t.\tID=m2;Parent=g2;extra_copy_number=0",
                "2\tLiftoff\tCDS\t531\t680\t.\t-\t0\tID=c2;Parent=m2;extra_copy_number=0",
                # AT3G01030: extra copy -> ambiguous
                "3\tLiftoff\tgene\t801\t950\t.\t+\t.\tID=g3;locus_tag=AT3G01030;extra_copy_number=0",
                "3\tLiftoff\tmRNA\t801\t950\t.\t+\t.\tID=m3;Parent=g3;extra_copy_number=0",
                "3\tLiftoff\tCDS\t811\t940\t.\t+\t0\tID=c3;Parent=m3;extra_copy_number=0",
                "3\tLiftoff\tgene\t2801\t2950\t.\t+\t.\tID=g3_1;locus_tag=AT3G01030;extra_copy_number=1",
                # AT4G01040: absent -> unlifted
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    res = compare_liftoff_to_tair12(
        {"AT1G01010", "AT2G01020", "AT3G01030", "AT4G01040"},
        lifted_gff,
        tair12_gff,
    )
    assert res["total"] == 4
    assert res["lifted_checked"] == 1
    assert res["lifted_failed_check"] == 1
    assert res["ambiguous"] == 1
    assert res["unlifted"] == 1
