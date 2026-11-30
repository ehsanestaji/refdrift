"""Protein-level locus comparison, lifted-footprint split/merge check, and TAIR12 count check."""

from __future__ import annotations

import gzip
import json
from collections import Counter, defaultdict
from dataclasses import asdict
from pathlib import Path
from typing import Any

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.consequence import CODON_TABLE, Transcript, parse_transcripts
from tair12audit.history import A0Map, LocusModel, parse_gff3_loci
from tair12audit.liftcheck import ChainIndex, load_fasta, revcomp
from tair12audit.stats import wilson_ci


def translate_locus_proteomes(
    tx_by_chr: dict[str, list[Transcript]],
    seqs: dict[str, str],
) -> dict[str, set[str]]:
    """Return distinct terminal-stop-stripped protein sequences per nuclear AGI."""
    proteomes: dict[str, set[str]] = defaultdict(set)
    for ch, txs in tx_by_chr.items():
        if ch not in seqs:
            continue
        chrom_seq = seqs[ch]
        for tx in txs:
            if not tx.cds:
                continue
            nt = "".join(chrom_seq[s - 1 : e] for s, e in tx.cds).upper()
            if tx.strand == "-":
                nt = revcomp(nt)
            nt = nt[tx.phase :]
            prot = "".join(
                CODON_TABLE.get(nt[i : i + 3], "X") for i in range(0, len(nt) - 2, 3)
            ).rstrip("*")
            if prot:
                proteomes[tx.agi].add(prot)
    return dict(proteomes)


def compare_retained_proteomes(
    a0_map: A0Map,
    prot_a11: dict[str, set[str]],
    prot_t12: dict[str, set[str]],
) -> dict[str, Any]:
    """Compare encoded proteins locus-by-locus across retained Araport11 protein-coding AGIs."""
    counts: Counter[str] = Counter()
    longest_same = 0
    retained = 0
    for agi, st in a0_map.araport11_statuses.items():
        if st.araport11_biotype != "protein_coding":
            continue
        if st.status not in {"unchanged", "model_changed"}:
            counts[f"removed_{st.status}"] += 1
            continue
        retained += 1
        s1 = prot_a11.get(agi, set())
        s2 = prot_t12.get(agi, set())
        if not s2:
            counts["demoted_noncoding_or_pseudogene"] += 1
            continue
        l1 = max(s1, key=lambda x: (len(x), x)) if s1 else ""
        l2 = max(s2, key=lambda x: (len(x), x)) if s2 else ""
        if l1 == l2:
            longest_same += 1
        if s1 == s2:
            counts["identical_isoform_proteome"] += 1
        elif s1 & s2:
            counts["shared_protein_isoforms_pruned_or_added"] += 1
        else:
            counts["all_isoform_proteins_altered"] += 1

    any_preserved = (
        counts["identical_isoform_proteome"] + counts["shared_protein_isoforms_pruned_or_added"]
    )
    return {
        "araport11_protein_coding_total": retained
        + counts["removed_retired"]
        + counts["removed_reassigned"]
        + counts["removed_merged"]
        + counts["removed_split"],
        "retained_protein_coding_total": retained,
        "identical_isoform_proteome": asdict(
            wilson_ci(counts["identical_isoform_proteome"], retained)
        ),
        "longest_orf_identical": asdict(wilson_ci(longest_same, retained)),
        "at_least_one_exact_protein_preserved": asdict(wilson_ci(any_preserved, retained)),
        "shared_protein_isoforms_pruned_or_added": counts[
            "shared_protein_isoforms_pruned_or_added"
        ],
        "all_isoform_proteins_altered": asdict(
            wilson_ci(counts["all_isoform_proteins_altered"], retained)
        ),
        "demoted_noncoding_or_pseudogene": asdict(
            wilson_ci(counts["demoted_noncoding_or_pseudogene"], retained)
        ),
    }


def _parse_tair12_te_spans(tair12_gff: Path) -> dict[str, list[tuple[int, int]]]:
    te_by_chr: dict[str, list[tuple[int, int]]] = defaultdict(list)
    opener = gzip.open if tair12_gff.name.endswith(".gz") else open
    with opener(tair12_gff, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] != "gene":
                continue
            ch = normalize_nuclear_chrom(ps[0])
            if ch and "TE" in ps[8]:
                attrs = dict(kv.split("=", 1) for kv in ps[8].split(";") if "=" in kv)
                if "TE" in attrs.get("locus_tag", ""):
                    te_by_chr[ch].append((int(ps[3]) - 1, int(ps[4])))
    for ch in te_by_chr:
        te_by_chr[ch].sort()
    return dict(te_by_chr)


def decompose_retired_and_splits_merges(
    a0_map: A0Map,
    a11_loci: dict[str, LocusModel],
    t12_loci: dict[str, LocusModel],
    chain: ChainIndex,
    te_by_chr: dict[str, list[tuple[int, int]]],
    min_overlap: float = 0.5,
) -> dict[str, Any]:
    """Classify retired Araport11 loci by lifted Col-CC.v2 overlap with TAIR12 genes and TEs."""
    t12_by_chr: dict[tuple[str, str], list[tuple[int, int, str]]] = defaultdict(list)
    for agi, loc in t12_loci.items():
        ch = normalize_nuclear_chrom(loc.seqid)
        if ch and agi[:4] in {"AT1G", "AT2G", "AT3G", "AT4G", "AT5G"}:
            t12_by_chr[(ch, loc.strand)].append((loc.start - 1, loc.end, agi))
    for k in t12_by_chr:
        t12_by_chr[k].sort()

    retired_cls: Counter[str] = Counter()
    t12_covered: dict[str, list[tuple[str, str]]] = defaultdict(list)
    splits: list[dict[str, Any]] = []

    for agi, st in sorted(a0_map.araport11_statuses.items()):
        loc = a11_loci[agi]
        ch = normalize_nuclear_chrom(loc.seqid)
        if not ch:
            continue
        l_st, tgt = chain.lift_interval(ch, loc.start - 1, loc.end, loc.strand)
        if l_st != "unique" or tgt is None:
            if st.status == "retired":
                retired_cls["unlifted_or_ambiguous"] += 1
            continue
        q_chr, qs, qe, q_str = tgt
        q_len = max(qe - qs, 1)
        hits: list[str] = []
        for ts, te, tagi in t12_by_chr.get((q_chr, q_str), []):
            if ts >= qe:
                break
            if te <= qs:
                continue
            ov = min(qe, te) - max(qs, ts)
            if ov > 0 and (ov / q_len >= min_overlap or ov / max(te - ts, 1) >= min_overlap):
                hits.append(tagi)
                t12_covered[tagi].append((agi, st.status))

        if st.status != "retired":
            continue
        other = [h for h in hits if h != agi]
        if len(other) >= 2:
            retired_cls["putative_split_2plus_tair12_genes"] += 1
            splits.append(
                {"araport11_agi": agi, "biotype": st.araport11_biotype, "tair12_targets": other}
            )
        elif len(other) == 1:
            retired_cls["overlaps_single_tair12_gene"] += 1
        else:
            te_hit = any(
                min(qe, te) - max(qs, ts) >= min_overlap * q_len
                for ts, te in te_by_chr.get(q_chr, [])
                if ts < qe and te > qs
            )
            retired_cls["retyped_to_at_te_locus" if te_hit else "unannotated_on_colcc"] += 1

    merge_targets = {
        tagi: sorted({a for a, _ in rows})
        for tagi, rows in t12_covered.items()
        if len({a for a, _ in rows}) >= 2 and any(s in {"retired", "merged"} for _, s in rows)
    }
    retired_in_merges = {
        a
        for rows in t12_covered.values()
        if len({x for x, _ in rows}) >= 2 and any(s in {"retired", "merged"} for _, s in rows)
        for a, s in rows
        if s == "retired"
    }
    return {
        "retired_total": sum(retired_cls.values()),
        "retired_decomposition": dict(retired_cls),
        "putative_split_loci": len(splits),
        "putative_merge_target_tair12_loci": len(merge_targets),
        "retired_loci_in_putative_merges": len(retired_in_merges),
        "split_examples": splits[:10],
    }


def run_proteins_and_splits_audit(
    repo_root: Path,
    sources_cfg: dict[str, Any],
    a0_map: A0Map,
) -> dict[str, Any]:
    """Execute protein comparison, lifted-footprint split/merge check, and TAIR12 count check."""
    src = sources_cfg["sources"]
    path = lambda k: repo_root / src[k]["local_path"]  # noqa: E731
    t10 = {
        c: s
        for k, s in load_fasta(path("ncbi_tair10_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    col = {
        c: s
        for k, s in load_fasta(path("ncbi_tair12_fna")).items()
        if (c := normalize_nuclear_chrom(k))
    }
    tx_a11 = parse_transcripts(path("ncbi_araport11_tair10_gff3"))
    tx_t12 = parse_transcripts(path("ncbi_tair12_gff3"))
    p_a11 = translate_locus_proteomes(tx_a11, t10)
    p_t12 = translate_locus_proteomes(tx_t12, col)
    prot_summary = compare_retained_proteomes(a0_map, p_a11, p_t12)

    a11_loci, _, _ = parse_gff3_loci(path("ncbi_araport11_tair10_gff3"))
    t12_loci, _, _ = parse_gff3_loci(path("ncbi_tair12_gff3"))
    chain = ChainIndex(repo_root / "data/derived/chains/TAIR10_to_ColCCv2.num.chain")
    te_spans = _parse_tair12_te_spans(path("ncbi_tair12_gff3"))
    decomp = decompose_retired_and_splits_merges(a0_map, a11_loci, t12_loci, chain, te_spans)

    payload = {
        "protein_comparison": prot_summary,
        "retired_and_split_merge_decomposition": decomp,
        "reiser2026_table2_reconciliation": {
            "reiser2026_tair12_protein_coding": 26868,
            "insdc_gca978657495_nuclear_protein_coding": len(p_t12),
            "reiser2026_araport11_protein_coding": 27655,
            "insdc_gcf000001735_nuclear_protein_coding": len(p_a11),
            "insdc_tair12_nuclear_at_te_loci": sum(len(v) for v in te_spans.values()),
            "reiser2026_tair12_alt_spliced_genes": 5701,
            "reiser2026_araport11_alt_spliced_genes": 10695,
        },
    }
    out_p = repo_root / "data/derived/day1/proteins_and_splits.json"
    out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload
