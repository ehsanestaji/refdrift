from tair12audit.consequence import SEVERITY, Transcript, TranscriptIndex, classify_snp

# 1-based genome: positions 1..30. CDS ATG GCT TGG TAA on + strand spanning two exons.
SEQ = "NNATGGCNNNNNTTGGTAANNNNNNNNNNN"
#      123456789012345678901234567890


def _plus_tx() -> Transcript:
    return Transcript(agi="AT1G00010", strand="+", exons=[(1, 7), (13, 22)], cds=[(3, 7), (13, 19)])


def test_plus_strand_codons() -> None:
    idx = TranscriptIndex({"1": [_plus_tx()]})
    # ATG -> ATA at pos 5: start codon change
    assert classify_snp(idx, SEQ, "1", 5, "A")[0] == "stop_or_start_change"
    # GCT codon spans pos 6,7,13 ; pos 13 T->C gives GCC (Ala->Ala) synonymous
    assert classify_snp(idx, SEQ, "1", 13, "C")[0] == "synonymous"
    # pos 6 G->A gives ACT (Thr) missense
    assert classify_snp(idx, SEQ, "1", 6, "A")[0] == "missense"
    # TGG -> TGA at pos 16: stop gained
    assert classify_snp(idx, SEQ, "1", 16, "A")[0] == "stop_or_start_change"
    # intron donor +1 (pos 8) is splice site; mid-intron pos 10 is intron
    assert classify_snp(idx, SEQ, "1", 8, "A")[0] == "splice_site"
    assert classify_snp(idx, SEQ, "1", 10, "A")[0] == "intron"
    # 3' UTR exon base after stop
    assert classify_snp(idx, SEQ, "1", 21, "A")[0] == "utr"
    assert classify_snp(idx, SEQ, "1", 28, "A") == ("intergenic", frozenset())


def test_minus_strand_codon() -> None:
    # Reverse complement of ATGGCT is AGCCAT ; place at positions 1..6 on minus strand.
    seq = "AGCCATNNNN"
    tx = Transcript(agi="AT1G00020", strand="-", exons=[(1, 6)], cds=[(1, 6)])
    idx = TranscriptIndex({"1": [tx]})
    # genomic pos 6 is complement of the A of ATG; T->C on + strand changes ATG->GTG (start change)
    assert classify_snp(idx, seq, "1", 6, "C")[0] == "stop_or_start_change"
    # genomic pos 1 is complement of last T of GCT; A->G on + gives GCC: synonymous
    assert classify_snp(idx, seq, "1", 1, "G")[0] == "synonymous"
    assert SEVERITY[0] == "stop_or_start_change"
