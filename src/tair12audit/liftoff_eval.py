"""Liftoff v1.6.3 execution and Araport11-vs-TAIR12 gene-model concordance evaluator."""

from __future__ import annotations

import gzip
import re
import shutil
import subprocess
from collections import Counter
from dataclasses import asdict
from pathlib import Path
from typing import Any

from tair12audit.chain import normalize_nuclear_chrom
from tair12audit.liftcheck import load_fasta
from tair12audit.stats import wilson_ci

AGI_RE = re.compile(r"(?:^|[^A-Za-z0-9])(AT[1-5]G\d{4,5})(?![A-Za-z0-9])")


def find_liftoff_binary(repo_root: Path) -> str | None:
    """Locate Liftoff binary in workspace .tools/liftoff or system PATH."""
    local_bin = repo_root / ".tools" / "liftoff" / "bin" / "liftoff"
    if local_bin.exists():
        return str(local_bin)
    return shutil.which("liftoff")


def _extract_agi(attrs: dict[str, str], parent_map: dict[str, str]) -> str | None:
    par = attrs.get("Parent", "").split(",")[0]
    if par and par in parent_map:
        return parent_map[par]
    for key in ("locus_tag", "Name", "gene", "ID"):
        val = attrs.get(key, "")
        m = AGI_RE.search(val)
        if m:
            return m.group(1).upper()
    return None


def parse_gff_gene_models(
    gff_path: Path,
) -> tuple[dict[str, set[tuple[str, int, int, str]]], set[str]]:
    """Extract per-AGI CDS intervals (or exon intervals if non-coding) and multi-copy AGIs."""
    cds_by_agi: dict[str, set[tuple[str, int, int, str]]] = {}
    exon_by_agi: dict[str, set[tuple[str, int, int, str]]] = {}
    all_agis: set[str] = set()
    multi_copy_agis: set[str] = set()
    id_to_agi: dict[str, str] = {}
    excluded_ids: set[str] = set()

    opener = gzip.open if gff_path.suffix == ".gz" else open
    with opener(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ch = normalize_nuclear_chrom(p[0])
            if ch is None:
                continue
            ftype, s0, e0, strand = p[2], int(p[3]) - 1, int(p[4]), p[6]
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            fid = attrs.get("ID", "")
            par_first = attrs.get("Parent", "").split(",")[0]

            extra_copy = int(attrs.get("extra_copy_number", "0") or "0")
            agi = _extract_agi(attrs, id_to_agi)
            if extra_copy > 0:
                if agi:
                    multi_copy_agis.add(agi)
                if fid:
                    excluded_ids.add(fid)
                continue
            if par_first and par_first in excluded_ids:
                if fid:
                    excluded_ids.add(fid)
                continue

            if fid and agi:
                id_to_agi[fid] = agi
            if ftype in {"gene", "pseudogene"} and agi:
                all_agis.add(agi)
            elif ftype == "CDS" and agi:
                cds_by_agi.setdefault(agi, set()).add((ch, s0, e0, strand))
            elif ftype == "exon" and agi:
                exon_by_agi.setdefault(agi, set()).add((ch, s0, e0, strand))

    models: dict[str, set[tuple[str, int, int, str]]] = {}
    for agi in all_agis | set(cds_by_agi) | set(exon_by_agi):
        if agi in cds_by_agi and cds_by_agi[agi]:
            models[agi] = cds_by_agi[agi]
        elif agi in exon_by_agi and exon_by_agi[agi]:
            models[agi] = exon_by_agi[agi]
    return models, multi_copy_agis


def compare_liftoff_to_tair12(
    araport11_agis: set[str],
    lifted_gff: Path,
    tair12_gff: Path,
) -> dict[str, Any]:
    """Compare Liftoff-mapped Araport11 gene models against TAIR12 models for retained AGIs."""
    t12_models, _ = parse_gff_gene_models(tair12_gff)
    lifted_models, multi_copy_agis = parse_gff_gene_models(lifted_gff)

    retained_agis = sorted(araport11_agis & set(t12_models))
    counts: Counter[str] = Counter()
    for agi in retained_agis:
        if agi not in lifted_models:
            counts["unlifted"] += 1
        elif agi in multi_copy_agis:
            counts["ambiguous"] += 1
        elif lifted_models[agi] == t12_models[agi]:
            counts["lifted_checked"] += 1
        else:
            counts["lifted_failed_check"] += 1

    tot = sum(counts.values())
    non_ok = counts["lifted_failed_check"] + counts["ambiguous"] + counts["unlifted"]
    return {
        "total": tot,
        "lifted_checked": counts["lifted_checked"],
        "lifted_failed_check": counts["lifted_failed_check"],
        "ambiguous": counts["ambiguous"],
        "unlifted": counts["unlifted"],
        "non_unambiguous_or_failed": non_ok,
        "non_unambiguous_wilson_95ci": asdict(wilson_ci(non_ok, tot)),
    }


def run_liftoff_audit(
    repo_root: Path,
    tair10_fna: Path,
    colcc_fna: Path,
    araport11_gff: Path,
    tair12_gff: Path,
    work_dir: Path,
    threads: int = 8,
) -> dict[str, Any]:
    """Prepare nuclear inputs, execute Liftoff v1.6.3 if not cached, and compare with TAIR12."""
    liftoff_bin = find_liftoff_binary(repo_root)
    if liftoff_bin is None:
        raise RuntimeError("Liftoff binary not found in .tools/liftoff/bin/liftoff or PATH")

    work_dir.mkdir(parents=True, exist_ok=True)
    lifted_gff = work_dir / "araport11_liftoff_colccv2.gff3"
    unmapped_txt = work_dir / "unmapped_features.txt"
    a11_nuc_gff = work_dir / "araport11_nuclear_num.gff3"

    araport11_agis: set[str] = set()
    if not a11_nuc_gff.exists():
        skip_types = {"region", "sequence_feature", "cDNA_match", "match"}
        with (
            gzip.open(araport11_gff, "rt", encoding="utf-8", errors="replace") as fin,
            a11_nuc_gff.open("w", encoding="utf-8") as fout,
        ):
            fout.write("##gff-version 3\n")
            for line in fin:
                if line.startswith("#"):
                    continue
                p = line.split("\t")
                if len(p) < 9:
                    continue
                ch = normalize_nuclear_chrom(p[0])
                if ch is None or p[2] in skip_types:
                    continue
                p[0] = ch
                if p[2] in {"gene", "pseudogene"}:
                    m = AGI_RE.search(p[8])
                    if m:
                        araport11_agis.add(m.group(1).upper())
                fout.write("\t".join(p))
        types_txt = work_dir / "feature_types.txt"
        types_txt.write_text("pseudogene\n", encoding="utf-8")
    else:
        with a11_nuc_gff.open("r", encoding="utf-8") as fin:
            for line in fin:
                if line.startswith("#"):
                    continue
                p = line.split("\t", 4)
                if len(p) >= 4 and p[2] in {"gene", "pseudogene"}:
                    m = AGI_RE.search(line)
                    if m:
                        araport11_agis.add(m.group(1).upper())

    if not lifted_gff.exists() or lifted_gff.stat().st_size == 0:
        ref_fa = work_dir / "tair10_num.fa"
        tgt_fa = work_dir / "colcc_num.fa"
        for src, dst in ((tair10_fna, ref_fa), (colcc_fna, tgt_fa)):
            if not dst.exists():
                seqs = {
                    c: s
                    for k, s in load_fasta(src).items()
                    if (c := normalize_nuclear_chrom(k)) is not None
                }
                with dst.open("w", encoding="utf-8") as fh:
                    for ch in sorted(seqs):
                        fh.write(f">{ch}\n{seqs[ch]}\n")
        chroms_csv = work_dir / "chroms.csv"
        chroms_csv.write_text("\n".join(f"{c},{c}" for c in range(1, 6)) + "\n", encoding="utf-8")
        inter_dir = work_dir / "intermediate"
        cmd = [
            liftoff_bin,
            "-g",
            str(a11_nuc_gff),
            "-o",
            str(lifted_gff),
            "-u",
            str(unmapped_txt),
            "-dir",
            str(inter_dir),
            "-chroms",
            str(chroms_csv),
            "-copies",
            "-sc",
            "0.98",
            "-exclude_partial",
            "-p",
            str(threads),
        ]
        mm2_bin = Path(liftoff_bin).parent / "minimap2"
        if mm2_bin.exists():
            cmd.extend(["-m", str(mm2_bin)])
        types_txt = work_dir / "feature_types.txt"
        if types_txt.exists() and types_txt.read_text(encoding="utf-8").strip():
            cmd.extend(["-f", str(types_txt)])
        cmd.extend([str(tgt_fa), str(ref_fa)])
        subprocess.run(cmd, check=True)

    res = compare_liftoff_to_tair12(araport11_agis, lifted_gff, tair12_gff)
    res["tool"] = "Liftoff v1.6.3 (-copies -sc 0.98 -exclude_partial)"
    return res
