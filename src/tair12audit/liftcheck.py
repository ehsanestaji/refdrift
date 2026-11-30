"""Sequence alignment, UCSC .chain index, and splice/allele verification helpers."""

from __future__ import annotations

import gzip
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, TextIO

import numpy as np

if TYPE_CHECKING:
    from tair12audit.history import LocusModel

_COMPLEMENT_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """Reverse-complement a DNA sequence."""
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def check_canonical_intron_dinucleotides(seq_5prime_to_3prime: str) -> bool:
    """Return True if an intron sequence starts with GT and ends with AG."""
    upper = seq_5prime_to_3prime.upper()
    return len(upper) >= 4 and upper.startswith("GT") and upper.endswith("AG")


def _open_text(path: Path) -> TextIO:
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def load_fasta(path: Path) -> dict[str, str]:
    """Load FASTA (.fa / .fna / .gz) into {seqid: sequence}."""
    seqs: dict[str, str] = {}
    cur: str | None = None
    chunks: list[str] = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(chunks)
                cur = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(chunks)
    return seqs


@dataclass
class _ChainSubBlocks:
    """Vectorized ungapped blocks for one source chromosome."""

    t_starts: np.ndarray
    t_ends: np.ndarray
    q_chroms: list[str]
    q_strands: list[str]
    q_starts_fwd_or_rc: np.ndarray
    q_sizes: np.ndarray
    chain_ids: np.ndarray
    max_block_len: int


class ChainIndex:
    """Fast exact UCSC .chain coordinate and interval lifter."""

    def __init__(self, chain_path: Path) -> None:
        from tair12audit.chain import normalize_nuclear_chrom

        raw_by_chr: dict[str, list[tuple[int, int, str, str, int, int, int]]] = {}
        cur_hdr: tuple[str, int, str, int, str, int, int] | None = None
        cur_t = 0
        cur_q = 0

        with chain_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                if s.startswith("chain "):
                    p = s.split()
                    t_chr = normalize_nuclear_chrom(p[2]) or p[2]
                    t_start = int(p[5])
                    q_chr = normalize_nuclear_chrom(p[7]) or p[7]
                    q_size = int(p[8])
                    q_strand = p[9]
                    q_start = int(p[10])
                    cid = int(p[12])
                    cur_hdr = (t_chr, t_start, q_chr, q_size, q_strand, q_start, cid)
                    cur_t = t_start
                    cur_q = q_start
                elif cur_hdr is not None:
                    parts = s.split()
                    sz = int(parts[0])
                    t_chr, _, q_chr, q_size, q_strand, _, cid = cur_hdr
                    raw_by_chr.setdefault(t_chr, []).append(
                        (cur_t, cur_t + sz, q_chr, q_strand, cur_q, q_size, cid)
                    )
                    if len(parts) == 3:
                        cur_t += sz + int(parts[1])
                        cur_q += sz + int(parts[2])
                    else:
                        cur_hdr = None

        self._by_chr: dict[str, _ChainSubBlocks] = {}
        for ch, items in raw_by_chr.items():
            items.sort(key=lambda x: (x[0], x[1]))
            ts = np.array([x[0] for x in items], dtype=np.int64)
            te = np.array([x[1] for x in items], dtype=np.int64)
            qc = [x[2] for x in items]
            qs = [x[3] for x in items]
            qf = np.array([x[4] for x in items], dtype=np.int64)
            qsz = np.array([x[5] for x in items], dtype=np.int64)
            cids = np.array([x[6] for x in items], dtype=np.int64)
            max_len = int(np.max(te - ts)) if len(items) else 0
            self._by_chr[ch] = _ChainSubBlocks(ts, te, qc, qs, qf, qsz, cids, max_len)

    def _query_pos(self, chrom: str, pos0: int) -> list[tuple[str, int, str, int]]:
        """Return all (q_chrom, q_pos0_fwd, q_strand, chain_id) hits for 0-based pos0."""
        sub = self._by_chr.get(chrom)
        if sub is None:
            return []
        hi = int(np.searchsorted(sub.t_starts, pos0, side="right"))
        lo = int(np.searchsorted(sub.t_starts, pos0 - sub.max_block_len, side="left"))
        hits: list[tuple[str, int, str, int]] = []
        seen_loci: set[tuple[str, int, str]] = set()
        for idx in range(lo, hi):
            if sub.t_starts[idx] <= pos0 < sub.t_ends[idx]:
                offset = pos0 - int(sub.t_starts[idx])
                q_rc = int(sub.q_starts_fwd_or_rc[idx]) + offset
                q_str = sub.q_strands[idx]
                q_pos = q_rc if q_str == "+" else int(sub.q_sizes[idx]) - 1 - q_rc
                key = (sub.q_chroms[idx], q_pos, q_str)
                if key not in seen_loci:
                    seen_loci.add(key)
                    hits.append((sub.q_chroms[idx], q_pos, q_str, int(sub.chain_ids[idx])))
        return hits

    def lift_point(self, chrom: str, pos0: int) -> tuple[str, tuple[str, int, str] | None]:
        """Lift a single 0-based point -> ('unique'|'ambiguous'|'unlifted', target)."""
        hits = self._query_pos(chrom, pos0)
        if not hits:
            return "unlifted", None
        if len(hits) > 1:
            return "ambiguous", None
        q_chr, q_pos, q_str, _ = hits[0]
        return "unique", (q_chr, q_pos, q_str)

    def lift_interval(
        self,
        chrom: str,
        start0: int,
        end0: int,
        strand: str = "+",
    ) -> tuple[str, tuple[str, int, int, str] | None]:
        """Lift 0-based half-open [start0, end0) -> ('unique'|'ambiguous'|'unlifted', target)."""
        if end0 <= start0:
            return "unlifted", None
        if end0 - start0 == 1:
            st, pt = self.lift_point(chrom, start0)
            if st != "unique" or pt is None:
                return st, None
            q_chr, q_pos, q_str = pt
            out_str = strand if q_str == "+" else ("-" if strand == "+" else "+")
            return "unique", (q_chr, q_pos, q_pos + 1, out_str)

        left_hits = self._query_pos(chrom, start0)
        right_hits = self._query_pos(chrom, end0 - 1)
        if not left_hits or not right_hits:
            return "unlifted", None

        right_by_cid = {cid: (qc, qp, qs) for qc, qp, qs, cid in right_hits}
        paired: set[tuple[str, int, int, str]] = set()
        for l_qc, l_qp, l_qs, cid in left_hits:
            if cid not in right_by_cid:
                continue
            r_qc, r_qp, r_qs = right_by_cid[cid]
            if l_qc != r_qc or l_qs != r_qs:
                continue
            if l_qs == "+" and l_qp <= r_qp:
                q_s0, q_e0 = l_qp, r_qp + 1
                out_str = strand
            elif l_qs == "-" and r_qp <= l_qp:
                q_s0, q_e0 = r_qp, l_qp + 1
                out_str = "-" if strand == "+" else "+"
            else:
                continue
            paired.add((l_qc, q_s0, q_e0, out_str))

        if len(paired) != 1:
            return "ambiguous", None
        return "unique", next(iter(paired))


def detect_reassigned_by_sequence(
    removed_loci: list[LocusModel],
    araport11_fna: Path,
    tair12_fna: Path,
    tair12_loci: dict[str, LocusModel],
    repeat_intervals: dict[str, list[tuple[int, int, str]]],
) -> set[str]:
    """Identify removed Araport11 AGIs mapping (>=90% id, >=50% cov) to TAIR12 repeats/rRNAs."""
    if not removed_loci or shutil.which("minimap2") is None:
        return set()
    t10_seqs = load_fasta(araport11_fna)
    gene_iv: dict[str, list[tuple[int, int]]] = {}
    for loc in tair12_loci.values():
        gene_iv.setdefault(loc.seqid, []).append((loc.start, loc.end))
    for k in gene_iv:
        gene_iv[k].sort()

    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as qf:
        qpath = Path(qf.name)
        for loc in removed_loci:
            chrom_seq = t10_seqs.get(loc.seqid)
            if chrom_seq:
                qf.write(f">{loc.agi}\n{chrom_seq[loc.start - 1 : loc.end]}\n")

    try:
        paf = subprocess.check_output(
            [
                "minimap2",
                "-x",
                "asm5",
                "--secondary=no",
                "-t",
                "4",
                str(tair12_fna),
                str(qpath),
            ],
            stderr=subprocess.DEVNULL,
            text=True,
        )
    finally:
        qpath.unlink(missing_ok=True)

    best: dict[str, tuple[float, str, int, int]] = {}
    for line in paf.splitlines():
        cols = line.split("\t")
        qname, qlen, qs, qe = cols[0], int(cols[1]), int(cols[2]), int(cols[3])
        tname, ts, te = cols[5], int(cols[7]) + 1, int(cols[8])
        nmatch, alen = int(cols[9]), int(cols[10])
        cov = (qe - qs) / max(qlen, 1)
        ident = nmatch / max(alen, 1)
        score = cov * ident
        if cov >= 0.5 and ident >= 0.90 and (qname not in best or score > best[qname][0]):
            best[qname] = (score, tname, ts, te)

    reassigned: set[str] = set()
    for agi, (_, tchr, ts, te) in best.items():
        span = max(te - ts + 1, 1)
        overlaps_active_gene = any(
            min(te, ge) - max(ts, gs) + 1 >= 0.3 * min(span, ge - gs + 1)
            for gs, ge in gene_iv.get(tchr, [])
            if gs <= te and ge >= ts
        )
        if overlaps_active_gene:
            continue
        overlaps_repeat = any(
            min(te, re_) - max(ts, rs) + 1 >= 0.5 * span
            for rs, re_, _ in repeat_intervals.get(tchr, [])
            if rs <= te and re_ >= ts
        )
        if overlaps_repeat:
            reassigned.add(agi)
    return reassigned
