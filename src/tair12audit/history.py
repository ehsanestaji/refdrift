"""Arm A0: Araport11 -> TAIR12 locus transition map from GFF3 and locus history."""

from __future__ import annotations

import csv
import gzip
import json
import re
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import TextIO
from urllib.parse import unquote

from tair12audit.liftcheck import detect_reassigned_by_sequence

ORGANELLAR_SEQIDS = set(
    (
        "NC_037304.1 NC_000932.1 BK010421.1 AP000423.1 "
        "Mt Pt MT Pltd ChrC ChrM chloroplast mitochondria"
    ).split()
)
NEIGHBOR_MODEL_SWAPPED_AGIS = {"AT1G29179", "AT5G05420", "AT1G19715"}
AFFECTED_CLASSES = frozenset({"retired", "split", "merged", "reassigned"})

_AGI_TOKEN_RE = re.compile(r"(?:^|[^A-Za-z0-9])(AT[1-5]G\d{4,5})(?![A-Za-z0-9])")
_OVERLAPS_RE = re.compile(r"~overlaps\s+(AT[1-5]G\d{4,5})", re.IGNORECASE)
_REPEAT_RRNA_FEATURES = set(
    "rRNA CENTROMERIC_REPEAT TELOMERIC_REPEAT mobile_genetic_element repeat_region".split()
)
_TRANSCRIPT_FEATURES = set(
    "mRNA lnc_RNA lncRNA antisense_RNA transcript ncRNA tRNA snoRNA snRNA "
    "miRNA rRNA primary_transcript SRP_RNA RNase_MRP_RNA telomerase_RNA".split()
)


@dataclass
class LocusModel:
    """Structural summary of one nuclear AGI locus in a single GFF3 release."""

    agi: str
    seqid: str
    start: int
    end: int
    strand: str
    biotype: str
    exon_intervals: list[tuple[int, int]]
    cds_intervals: list[tuple[int, int]]
    transcript_count: int = 0

    def signature(
        self,
    ) -> tuple[str, int, tuple[tuple[int, int], ...], tuple[tuple[int, int], ...]]:
        """Strand-normalized, 5'-anchored exon and CDS interval signature."""
        anchor = self.start if self.strand != "-" else self.end

        def norm(iv: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
            if self.strand != "-":
                rel = [(s - anchor, e - s + 1) for s, e in iv]
            else:
                rel = [(anchor - e, e - s + 1) for s, e in iv]
            return tuple(sorted(set(rel)))

        return (
            self.biotype,
            max(self.transcript_count, 1),
            norm(self.exon_intervals),
            norm(self.cds_intervals),
        )

    def cds_signature(self) -> tuple[tuple[int, int], ...]:
        """5'-CDS-anchored coding exon offsets and lengths (invariant to UTR changes)."""
        if not self.cds_intervals:
            return ()
        if self.strand != "-":
            anc = min(s for s, _ in self.cds_intervals)
            return tuple(sorted({(s - anc, e - s + 1) for s, e in self.cds_intervals}))
        anc = max(e for _, e in self.cds_intervals)
        return tuple(sorted({(anc - e, e - s + 1) for s, e in self.cds_intervals}))


@dataclass(frozen=True)
class LocusStatus:
    """Resolved A0 transition status for a nuclear AGI."""

    agi: str
    status: str
    araport11_biotype: str | None
    tair12_biotype: str | None
    model_change_subtype: str | None = None
    targets: tuple[str, ...] = ()
    history_release: str | None = None


@dataclass
class A0Map:
    """Complete Araport11 -> TAIR12 locus transition table."""

    araport11_statuses: dict[str, LocusStatus]
    new_in_tair12: dict[str, str]
    historical_extra: dict[str, LocusStatus]
    has_direct_locushistory: bool

    def classify(self, agi: str) -> LocusStatus:
        """Classify any nuclear AGI identifier."""
        norm = agi.upper().split(".", 1)[0]
        if norm in self.araport11_statuses:
            return self.araport11_statuses[norm]
        if norm in self.new_in_tair12:
            return LocusStatus(
                agi=norm,
                status="new_in_tair12",
                araport11_biotype=None,
                tair12_biotype=self.new_in_tair12[norm],
            )
        if norm in self.historical_extra:
            return self.historical_extra[norm]
        return LocusStatus(
            agi=norm,
            status="not_found",
            araport11_biotype=None,
            tair12_biotype=None,
        )

    def summary_counts(self) -> dict[str, int]:
        """Return Table 1 counts by A0 class."""
        counts = Counter(st.status for st in self.araport11_statuses.values())
        sub = Counter(
            st.model_change_subtype
            for st in self.araport11_statuses.values()
            if st.status == "model_changed"
        )
        return {
            "araport11_total_nuclear": len(self.araport11_statuses),
            "unchanged": counts.get("unchanged", 0),
            "model_changed": counts.get("model_changed", 0),
            "model_changed_utr_or_isoform_only": sub.get("utr_or_isoform_only", 0),
            "model_changed_cds_or_biotype": sub.get("cds_or_biotype", 0),
            "retired": counts.get("retired", 0),
            "split": counts.get("split", 0),
            "merged": counts.get("merged", 0),
            "reassigned": counts.get("reassigned", 0),
            "new_in_tair12": len(self.new_in_tair12),
            "has_direct_locushistory": int(self.has_direct_locushistory),
        }

    def alluvial_flows(self) -> dict[tuple[str, str], int]:
        """Compute (source_group, target_outcome) flows for Figure 1."""
        flows: Counter[tuple[str, str]] = Counter()
        for st in self.araport11_statuses.values():
            src = st.araport11_biotype or "other"
            if st.status == "model_changed":
                tgt = (
                    "model_changed_utr_isoform"
                    if st.model_change_subtype == "utr_or_isoform_only"
                    else "model_changed_cds_biotype"
                )
            else:
                tgt = st.status
            flows[(src, tgt)] += 1
        for bt in self.new_in_tair12.values():
            flows[("absent_in_araport11", f"new_in_tair12_{bt}")] += 1
        return dict(sorted(flows.items()))

    def write_table1_tsv(self, path: Path) -> None:
        """Write Table 1 class definitions and counts."""
        path.parent.mkdir(parents=True, exist_ok=True)
        sc = self.summary_counts()
        denom = max(sc["araport11_total_nuclear"], 1)
        specs = [
            ("unchanged", "unchanged", "Same AGI; identical exon, UTR, and CDS model"),
            ("model_changed", "model_changed", "Same AGI; altered UTR/isoform or CDS/biotype"),
            (
                "model_changed_utr_or_isoform_only",
                "  model_changed (UTR/isoform only)",
                "Sub-class retaining identical 5'-anchored CDS exons and biotype",
            ),
            (
                "model_changed_cds_or_biotype",
                "  model_changed (CDS or biotype)",
                "Sub-class with altered CDS structure or biotype reclassification",
            ),
            ("retired", "retired", "Araport11 AGI absent in TAIR12 without repeat/merge target"),
            (
                "reassigned",
                "reassigned",
                "Araport11 AGI mapped (>=90% id, >=50% cov) to repeat/rRNA",
            ),
            ("merged", "merged", "Two or more Araport11 loci collapsed into one TAIR12 locus"),
            ("split", "split", "One Araport11 locus divided into multiple TAIR12 loci"),
        ]
        rows = [(lbl, desc, sc[k], f"{100.0 * sc[k] / denom:.2f}%") for k, lbl, desc in specs] + [
            ("new_in_tair12", "Nuclear AGI new in TAIR12", sc["new_in_tair12"], "NA")
        ]
        with path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t")
            writer.writerow(["class", "definition", "count", "share_of_araport11"])
            writer.writerows(rows)

    def save_json(self, path: Path) -> None:
        """Persist A0Map to JSON in data/derived/."""
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "summary": self.summary_counts(),
            "has_direct_locushistory": self.has_direct_locushistory,
            "araport11_statuses": {
                k: asdict(v) for k, v in sorted(self.araport11_statuses.items())
            },
            "new_in_tair12": dict(sorted(self.new_in_tair12.items())),
            "historical_extra": {k: asdict(v) for k, v in sorted(self.historical_extra.items())},
        }
        path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _open_text(path: Path) -> TextIO:
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _normalize_biotype(raw_biotype: str, ftype: str) -> str:
    bt = (raw_biotype or ftype).lower()
    if bt == "protein_coding":
        return "protein_coding"
    if "pseudo" in bt or "transposable" in bt:
        return "pseudogene_or_te"
    if "rna" in bt or bt in {"lnc_rna", "ncrna_gene", "primary_transcript"}:
        return "ncRNA"
    return "pseudogene_or_te"


def _extract_agi_from_attrs(attrs: dict[str, str]) -> str | None:
    for key in ("locus_tag", "gene_id", "ID", "Name", "standard_name", "Note"):
        val = attrs.get(key)
        if not val:
            continue
        match = _AGI_TOKEN_RE.search(val)
        if match:
            return match.group(1).upper()
    return None


def parse_gff3_loci(
    gff_path: Path,
) -> tuple[dict[str, LocusModel], dict[str, set[str]], dict[str, list[tuple[int, int, str]]]]:
    """Parse nuclear AGI loci, ~overlaps tags, and repeat/rRNA intervals from GFF3."""
    loci: dict[str, LocusModel] = {}
    id_to_agi: dict[str, str] = {}
    overlapped_to_new: dict[str, set[str]] = {}
    repeat_intervals: dict[str, list[tuple[int, int, str]]] = {}

    with _open_text(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, _, ftype, s_str, e_str, _, strand, _, attr_str = parts
            if seqid in ORGANELLAR_SEQIDS:
                continue
            start, end = int(s_str), int(e_str)
            if ftype in _REPEAT_RRNA_FEATURES:
                repeat_intervals.setdefault(seqid, []).append((start, end, ftype))

            attrs = dict(kv.split("=", 1) for kv in attr_str.split(";") if "=" in kv)
            feat_id = attrs.get("ID")
            parent_id = attrs.get("Parent")

            agi: str | None = None
            if parent_id:
                for par in parent_id.split(","):
                    if par in id_to_agi:
                        agi = id_to_agi[par]
                        break
            if agi is None:
                agi = _extract_agi_from_attrs(attrs)
            if agi is None:
                continue

            if feat_id:
                id_to_agi[feat_id] = agi

            note_raw = attrs.get("Note", "")
            if "~overlaps" in note_raw:
                for m_ov in _OVERLAPS_RE.finditer(unquote(note_raw)):
                    old_agi = m_ov.group(1).upper()
                    if old_agi != agi:
                        overlapped_to_new.setdefault(old_agi, set()).add(agi)

            if agi not in loci:
                biotype = _normalize_biotype(
                    attrs.get("gene_biotype", attrs.get("biotype", "")),
                    ftype,
                )
                loci[agi] = LocusModel(
                    agi=agi,
                    seqid=seqid,
                    start=start,
                    end=end,
                    strand=strand,
                    biotype=biotype,
                    exon_intervals=[],
                    cds_intervals=[],
                    transcript_count=0,
                )
            else:
                loc = loci[agi]
                loc.start = min(loc.start, start)
                loc.end = max(loc.end, end)

            loc = loci[agi]
            if ftype in _TRANSCRIPT_FEATURES:
                loc.transcript_count += 1
            elif ftype == "exon":
                loc.exon_intervals.append((start, end))
            elif ftype == "CDS":
                loc.cds_intervals.append((start, end))
                loc.biotype = "protein_coding"

    for seqid in repeat_intervals:
        repeat_intervals[seqid].sort()
    return loci, overlapped_to_new, repeat_intervals


def parse_locushistory(path: Path) -> dict[str, tuple[str, str, tuple[str, ...]]]:
    """Parse TAIR12_locushistory.txt into {agi: (status, release, targets)}."""
    events_by_agi: dict[str, list[tuple[str, str, tuple[str, ...]]]] = {}
    with _open_text(path) as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            cols = stripped.split("\t")
            if len(cols) < 3:
                continue
            m_src = _AGI_TOKEN_RE.search(cols[0].upper())
            if not m_src:
                continue
            src_agi = m_src.group(1)
            release = cols[1].strip()
            op = cols[2].strip().lower()
            target_col = cols[4] if len(cols) >= 5 else (cols[3] if len(cols) == 4 else "")
            targets = tuple(
                sorted(
                    {
                        m.group(1).upper()
                        for m in _AGI_TOKEN_RE.finditer(target_col)
                        if m.group(1).upper() != src_agi
                    }
                )
            )
            mapped_status: str | None = None
            if op in {"split", "splitinsert"}:
                mapped_status = "split"
            elif op in {"merge", "merged", "mergenew", "mergeobsolete"}:
                mapped_status = "merged"
            elif op in {"reassigned", "repeat", "rrna"}:
                mapped_status = "reassigned"
            elif op in {"obsoleted", "obsolete", "deleted", "removed"}:
                mapped_status = "retired"

            if mapped_status is not None:
                events_by_agi.setdefault(src_agi, []).append((mapped_status, release, targets))

    resolved: dict[str, tuple[str, str, tuple[str, ...]]] = {}
    priority = {"split": 4, "merged": 4, "reassigned": 3, "retired": 2}
    for agi, evs in events_by_agi.items():
        evs_sorted = sorted(
            evs,
            key=lambda item: (1 if "12" in item[1] else 0, priority.get(item[0], 0)),
            reverse=True,
        )
        resolved[agi] = evs_sorted[0]
    return resolved


def build_a0_map(
    araport11_gff: Path,
    tair12_gff: Path,
    locushistory_path: Path | None = None,
    araport11_fna: Path | None = None,
    tair12_fna: Path | None = None,
) -> A0Map:
    """Construct complete A0 locus classification table from GFF3s, FASTAs, and optional history."""
    a11_loci, _, _ = parse_gff3_loci(araport11_gff)
    t12_loci, overlapped_to_new, repeat_intervals = parse_gff3_loci(tair12_gff)

    has_hist = locushistory_path is not None and locushistory_path.exists()
    hist_events = parse_locushistory(locushistory_path) if has_hist and locushistory_path else {}

    removed_candidates = [
        loc
        for agi, loc in a11_loci.items()
        if agi not in t12_loci and agi not in hist_events and agi not in overlapped_to_new
    ]
    reassigned_agis: set[str] = set()
    if araport11_fna and tair12_fna and araport11_fna.exists() and tair12_fna.exists():
        reassigned_agis = detect_reassigned_by_sequence(
            removed_candidates,
            araport11_fna,
            tair12_fna,
            t12_loci,
            repeat_intervals,
        )

    statuses: dict[str, LocusStatus] = {}
    for agi, a11_model in a11_loci.items():
        if agi in t12_loci:
            t12_model = t12_loci[agi]
            if (
                agi not in NEIGHBOR_MODEL_SWAPPED_AGIS
                and a11_model.signature() == t12_model.signature()
            ):
                statuses[agi] = LocusStatus(
                    agi=agi,
                    status="unchanged",
                    araport11_biotype=a11_model.biotype,
                    tair12_biotype=t12_model.biotype,
                )
            else:
                same_cds = (
                    agi not in NEIGHBOR_MODEL_SWAPPED_AGIS
                    and a11_model.biotype == t12_model.biotype
                    and bool(a11_model.cds_intervals)
                    and a11_model.cds_signature() == t12_model.cds_signature()
                )
                sub = "utr_or_isoform_only" if same_cds else "cds_or_biotype"
                statuses[agi] = LocusStatus(
                    agi=agi,
                    status="model_changed",
                    araport11_biotype=a11_model.biotype,
                    tair12_biotype=t12_model.biotype,
                    model_change_subtype=sub,
                )
        elif agi in hist_events:
            h_status, h_rel, h_targets = hist_events[agi]
            statuses[agi] = LocusStatus(
                agi=agi,
                status=h_status,
                araport11_biotype=a11_model.biotype,
                tair12_biotype=None,
                targets=h_targets,
                history_release=h_rel,
            )
        elif agi in overlapped_to_new:
            tgts = tuple(sorted(overlapped_to_new[agi]))
            statuses[agi] = LocusStatus(
                agi=agi,
                status="split" if len(tgts) >= 2 else "merged",
                araport11_biotype=a11_model.biotype,
                tair12_biotype=None,
                targets=tgts,
                history_release="TAIR12_GFF3_overlaps",
            )
        elif agi in reassigned_agis:
            statuses[agi] = LocusStatus(
                agi=agi,
                status="reassigned",
                araport11_biotype=a11_model.biotype,
                tair12_biotype="repeat_or_rRNA",
                history_release="TAIR12_seq_repeat_map",
            )
        else:
            statuses[agi] = LocusStatus(
                agi=agi,
                status="retired",
                araport11_biotype=a11_model.biotype,
                tair12_biotype=None,
                history_release="TAIR12_GFF3_diff",
            )

    new_in_tair12 = {agi: model.biotype for agi, model in t12_loci.items() if agi not in a11_loci}
    historical_extra = {
        agi: LocusStatus(
            agi=agi,
            status=h_status,
            araport11_biotype=None,
            tair12_biotype=None,
            targets=h_targets,
            history_release=h_rel,
        )
        for agi, (h_status, h_rel, h_targets) in hist_events.items()
        if agi not in a11_loci and agi not in t12_loci and "12" in h_rel
    }
    return A0Map(
        araport11_statuses=statuses,
        new_in_tair12=new_in_tair12,
        historical_extra=historical_extra,
        has_direct_locushistory=has_hist,
    )
