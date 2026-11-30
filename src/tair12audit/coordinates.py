"""Arm A2: Coordinate liftover and sequence checks across SNPs, exons, introns, and GEO BEDs."""

from __future__ import annotations

import csv
import gzip
import json
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.liftcheck import ChainIndex, check_canonical_intron_dinucleotides, revcomp
from tair12audit.stats import cluster_bootstrap_ci, wilson_ci


def _record_bin_failure(
    bins: dict[str, np.ndarray],
    totals: dict[str, np.ndarray],
    chrom: str,
    pos0: int,
    failed: bool,
    bin_size: int = 100_000,
) -> None:
    b_idx = pos0 // bin_size
    if chrom in totals and 0 <= b_idx < len(totals[chrom]):
        totals[chrom][b_idx] += 1
        if failed:
            bins[chrom][b_idx] += 1


def _summarize_outcomes(counts: Counter[str]) -> dict[str, Any]:
    tot = sum(counts.values())
    non_ok = counts["lifted_failed_check"] + counts["ambiguous"] + counts["unlifted"]
    w_fail = wilson_ci(non_ok, tot)
    return {
        "total": tot,
        "lifted_checked": counts["lifted_checked"],
        "lifted_failed_check": counts["lifted_failed_check"],
        "ambiguous": counts["ambiguous"],
        "unlifted": counts["unlifted"],
        "non_unambiguous_or_failed": non_ok,
        "non_unambiguous_wilson_95ci": asdict(w_fail),
    }


def sample_1001g_snps(
    vcf_path: Path,
    tair10_nuc: dict[str, str],
    per_chrom_sample: int = 20_000,
    seed: int = 20261204,
) -> tuple[dict[str, list[tuple[int, str, str]]], int]:
    """Reservoir-sample biallelic SNPs per chromosome whose REF matches TAIR10."""
    rng = np.random.default_rng(seed)
    reservoirs: dict[str, list[tuple[int, str, str]]] = {str(c): [] for c in range(1, 6)}
    seen_counts: Counter[str] = Counter()

    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t", 6)
            if len(parts) < 5:
                continue
            ch = normalize_nuclear_chrom(parts[0])
            if ch is None:
                continue
            ref, alt = parts[3].upper(), parts[4].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            pos0 = int(parts[1]) - 1
            if pos0 < 0 or pos0 >= len(tair10_nuc[ch]) or tair10_nuc[ch][pos0].upper() != ref:
                continue

            seen_counts[ch] += 1
            n_seen = seen_counts[ch]
            bucket = reservoirs[ch]
            if len(bucket) < per_chrom_sample:
                bucket.append((pos0, ref, alt))
            else:
                j = int(rng.integers(0, n_seen))
                if j < per_chrom_sample:
                    bucket[j] = (pos0, ref, alt)
    return reservoirs, int(sum(seen_counts.values()))


def audit_1001g_snps(
    vcf_path: Path,
    idx: ChainIndex,
    tair10_nuc: dict[str, str],
    colcc_nuc: dict[str, str],
    fail_bins: dict[str, np.ndarray],
    tot_bins: dict[str, np.ndarray],
    per_chrom_sample: int = 20_000,
    seed: int = 20261204,
) -> dict[str, Any]:
    """Reservoir-sample 20,000 biallelic SNPs per chromosome and verify lifted REF alleles."""
    reservoirs, n_scanned = sample_1001g_snps(vcf_path, tair10_nuc, per_chrom_sample, seed)

    counts: Counter[str] = Counter()
    for ch in sorted(reservoirs):
        for pos0, ref, _alt in reservoirs[ch]:
            st, target = idx.lift_point(ch, pos0)
            if st != "unique" or target is None:
                counts[st] += 1
                _record_bin_failure(fail_bins, tot_bins, ch, pos0, True)
                continue
            q_chr, q_pos, q_str = target
            expected = ref if q_str == "+" else revcomp(ref)
            obs = colcc_nuc[q_chr][q_pos].upper()
            ok = obs == expected
            counts["lifted_checked" if ok else "lifted_failed_check"] += 1
            _record_bin_failure(fail_bins, tot_bins, ch, pos0, not ok)

    res = _summarize_outcomes(counts)
    res["eligible_biallelic_snps_scanned"] = n_scanned
    return res


def audit_araport11_exons_introns(
    araport11_gff: Path,
    tair12_gff: Path,
    idx: ChainIndex,
    tair10_nuc: dict[str, str],
    colcc_nuc: dict[str, str],
    fail_bins: dict[str, np.ndarray],
    tot_bins: dict[str, np.ndarray],
) -> dict[str, Any]:
    """Lift all Araport11 nuclear exons, canonical GT-AG introns, and compare gene CDS models."""
    tx_exons: dict[str, list[tuple[str, int, int, str]]] = {}
    gene_cds_a11: dict[str, tuple[str, str, set[tuple[int, int]]]] = {}
    id_to_agi: dict[str, str] = {}
    agi_re = __import__("re").compile(r"(?:^|[^A-Za-z0-9])(AT[1-5]G\d{4,5})(?![A-Za-z0-9])")

    with gzip.open(araport11_gff, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ch = normalize_nuclear_chrom(p[0])
            if ch is None:
                continue
            ftype, s0, e0, strand = p[2], int(p[3]) - 1, int(p[4]), p[6]
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            fid, par = attrs.get("ID", ""), attrs.get("Parent", "")
            agi = id_to_agi.get(par.split(",")[0])
            if agi is None:
                m = agi_re.search(attrs.get("locus_tag", "") or fid)
                if m:
                    agi = m.group(1).upper()
            if fid and agi:
                id_to_agi[fid] = agi

            if ftype == "exon" and par:
                for tx_id in par.split(","):
                    tx_exons.setdefault(tx_id, []).append((ch, s0, e0, strand))
            elif ftype == "CDS" and agi:
                rec = gene_cds_a11.setdefault(agi, (ch, strand, set()))
                rec[2].add((s0, e0))

    unique_exons = {iv for ivs in tx_exons.values() for iv in ivs}
    exon_counts: Counter[str] = Counter()
    for ch, s0, e0, strand in sorted(unique_exons):
        st, tgt = idx.lift_interval(ch, s0, e0, strand)
        if st != "unique" or tgt is None:
            exon_counts[st] += 1
            _record_bin_failure(fail_bins, tot_bins, ch, s0, True)
            continue
        q_chr, qs0, qe0, q_str = tgt
        orig_seq = tair10_nuc[ch][s0:e0].upper()
        lift_seq = colcc_nuc[q_chr][qs0:qe0].upper()
        if q_str != strand:
            lift_seq = revcomp(lift_seq)
        ratio = len(lift_seq) / max(len(orig_seq), 1)
        if len(lift_seq) == len(orig_seq):
            matches = sum(a == b for a, b in zip(orig_seq, lift_seq, strict=True))
            ok = (matches / max(len(orig_seq), 1)) >= 0.95
        else:
            ok = (0.95 <= ratio <= 1.05) and ("N" not in lift_seq)
        exon_counts["lifted_checked" if ok else "lifted_failed_check"] += 1
        _record_bin_failure(fail_bins, tot_bins, ch, s0, not ok)

    unique_introns: set[tuple[str, int, int, str]] = set()
    for ivs in tx_exons.values():
        if len(ivs) < 2:
            continue
        ivs_s = sorted(ivs, key=lambda x: x[1])
        for i in range(len(ivs_s) - 1):
            ch, _, prev_e0, strand = ivs_s[i]
            _, next_s0, _, _ = ivs_s[i + 1]
            if next_s0 - prev_e0 >= 4:
                unique_introns.add((ch, prev_e0, next_s0, strand))

    intron_counts: Counter[str] = Counter()
    non_gtag_tair10 = 0
    for ch, s0, e0, strand in sorted(unique_introns):
        raw_t10 = tair10_nuc[ch][s0:e0].upper()
        seq_t10 = raw_t10 if strand == "+" else revcomp(raw_t10)
        if not check_canonical_intron_dinucleotides(seq_t10):
            non_gtag_tair10 += 1
            continue
        st, tgt = idx.lift_interval(ch, s0, e0, strand)
        if st != "unique" or tgt is None:
            intron_counts[st] += 1
            _record_bin_failure(fail_bins, tot_bins, ch, s0, True)
            continue
        q_chr, qs0, qe0, m_str = tgt
        raw_col = colcc_nuc[q_chr][qs0:qe0].upper()
        seq_col = raw_col if m_str == "+" else revcomp(raw_col)
        len_ratio = (qe0 - qs0) / max(e0 - s0, 1)
        ok = check_canonical_intron_dinucleotides(seq_col) and (0.5 <= len_ratio <= 2.0)
        intron_counts["lifted_checked" if ok else "lifted_failed_check"] += 1
        _record_bin_failure(fail_bins, tot_bins, ch, s0, not ok)

    # Compare lifted Araport11 CDS coordinates directly against TAIR12 Col-CC.v2 CDS coordinates
    gene_cds_t12: dict[str, set[tuple[str, int, int]]] = {}
    t12_id_to_agi: dict[str, str] = {}
    with gzip.open(tair12_gff, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ch = normalize_nuclear_chrom(p[0])
            if ch is None:
                continue
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            fid, par = attrs.get("ID", ""), attrs.get("Parent", "")
            agi = t12_id_to_agi.get(par.split(",")[0])
            if agi is None:
                m = agi_re.search(attrs.get("locus_tag", "") or fid)
                if m:
                    agi = m.group(1).upper()
            if fid and agi:
                t12_id_to_agi[fid] = agi
            if p[2] == "CDS" and agi:
                gene_cds_t12.setdefault(agi, set()).add((ch, int(p[3]) - 1, int(p[4])))

    cds_model_counts: Counter[str] = Counter()
    for agi, (ch, strand, cds_set) in sorted(gene_cds_a11.items()):
        if agi not in gene_cds_t12:
            continue
        lifted_set: set[tuple[str, int, int]] = set()
        status_flag = "ok"
        for s0, e0 in cds_set:
            st, tgt = idx.lift_interval(ch, s0, e0, strand)
            if st != "unique" or tgt is None:
                status_flag = st
                break
            lifted_set.add((tgt[0], tgt[1], tgt[2]))
        if status_flag != "ok":
            cds_model_counts[status_flag] += 1
        elif lifted_set == gene_cds_t12[agi]:
            cds_model_counts["lifted_checked"] += 1
        else:
            cds_model_counts["lifted_failed_check"] += 1

    intron_summary = _summarize_outcomes(intron_counts)
    intron_summary["non_canonical_tair10_introns_excluded"] = non_gtag_tair10
    return {
        "araport11_exons": _summarize_outcomes(exon_counts),
        "araport11_gtag_introns": intron_summary,
        "retained_cds_models_vs_tair12": _summarize_outcomes(cds_model_counts),
    }


def audit_geo_bed_files(
    sampled_manifest: Path,
    idx: ChainIndex,
    tair10_nuc: dict[str, str],
    colcc_nuc: dict[str, str],
    fail_bins: dict[str, np.ndarray],
    tot_bins: dict[str, np.ndarray],
    seed: int = 20261204,
    repo_root: Path | None = None,
) -> dict[str, Any]:
    """Lift intervals across sampled GEO BED files and run length + k-mer sequence checks."""
    entries = json.loads(sampled_manifest.read_text(encoding="utf-8"))
    pooled_counts: Counter[str] = Counter()
    per_series_flags: dict[str, list[int]] = {}
    per_series_summary: list[dict[str, Any]] = []
    skipped_non_tair10_bounds = 0

    for item in entries:
        acc = item["accession"]
        raw_p = Path(item["local_path"])
        bpath = raw_p if raw_p.is_absolute() or repo_root is None else (repo_root / raw_p)
        if not bpath.exists():
            continue
        valid_peaks: list[tuple[str, int, int, str]] = []
        bounds_violations = 0
        with gzip.open(bpath, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith(("#", "track", "browser")):
                    continue
                cols = s.split()
                if len(cols) < 3:
                    continue
                ch = normalize_nuclear_chrom(cols[0])
                if ch is None:
                    continue
                try:
                    s0, e0 = int(cols[1]), int(cols[2])
                except ValueError:
                    continue
                if s0 < 0 or e0 <= s0:
                    continue
                if e0 > len(tair10_nuc[ch]):
                    bounds_violations += 1
                    continue
                strand = cols[5] if len(cols) >= 6 and cols[5] in {"+", "-"} else "+"
                valid_peaks.append((ch, s0, e0, strand))

        if bounds_violations > 0 or len(valid_peaks) < 10:
            skipped_non_tair10_bounds += 1
            continue

        # Cap >10,000-peak datasets deterministically so no single GSE dominates pooled counts
        rng = np.random.default_rng(seed + sum(ord(c) for c in acc))
        if len(valid_peaks) > 10_000:
            sel = sorted(int(i) for i in rng.choice(len(valid_peaks), size=10_000, replace=False))
            eval_peaks = [valid_peaks[i] for i in sel]
        else:
            eval_peaks = valid_peaks

        s_counts: Counter[str] = Counter()
        flags: list[int] = []
        for ch, s0, e0, strand in eval_peaks:
            st, tgt = idx.lift_interval(ch, s0, e0, strand)
            if st != "unique" or tgt is None:
                s_counts[st] += 1
                pooled_counts[st] += 1
                flags.append(1)
                _record_bin_failure(fail_bins, tot_bins, ch, s0, True)
                continue
            q_chr, qs0, qe0, m_str = tgt
            orig_len = e0 - s0
            lift_len = qe0 - qs0
            ratio = lift_len / max(orig_len, 1)
            ok = 0.8 <= ratio <= 1.25
            if ok and orig_len >= 20:
                t_seq = tair10_nuc[ch][s0:e0].upper()
                q_seq = colcc_nuc[q_chr][qs0:qe0].upper()
                if m_str != strand:
                    q_seq = revcomp(q_seq)
                # Fast 5-point anchor k-mer check across interval
                k = min(15, orig_len)
                step = max((orig_len - k) // 4, 1)
                probes = [t_seq[p : p + k] for p in range(0, orig_len - k + 1, step)][:5]
                hits = sum(1 for pr in probes if pr in q_seq)
                ok = hits >= max(len(probes) - 1, 1)
            cls = "lifted_checked" if ok else "lifted_failed_check"
            s_counts[cls] += 1
            pooled_counts[cls] += 1
            flags.append(0 if ok else 1)
            _record_bin_failure(fail_bins, tot_bins, ch, s0, not ok)

        per_series_flags[acc] = flags
        per_series_summary.append(
            {"accession": acc, "total_peaks": len(valid_peaks), **_summarize_outcomes(s_counts)}
        )

    out = _summarize_outcomes(pooled_counts)
    out["series_evaluated"] = len(per_series_flags)
    out["series_skipped_bounds_or_empty"] = skipped_non_tair10_bounds
    out["cluster_bootstrap_95ci"] = asdict(cluster_bootstrap_ci(per_series_flags, seed=seed))
    out["per_series"] = per_series_summary
    return out


def write_spatial_bins_tsv(
    fail_bins: dict[str, np.ndarray],
    tot_bins: dict[str, np.ndarray],
    out_tsv: Path,
    bin_size: int = 100_000,
) -> None:
    """Export 100 kb windowed non-unambiguous/failure rates across Chr1-Chr5."""
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            ["chrom", "start_bp", "end_bp", "total_features", "failed_or_ambig", "failure_rate"]
        )
        for ch in sorted(tot_bins):
            for idx in range(len(tot_bins[ch])):
                tot = int(tot_bins[ch][idx])
                fail = int(fail_bins[ch][idx])
                rate = round(fail / tot, 6) if tot > 0 else 0.0
                writer.writerow([ch, idx * bin_size, (idx + 1) * bin_size, tot, fail, rate])
