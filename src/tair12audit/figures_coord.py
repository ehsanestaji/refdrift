"""Figure 3 generator: coordinate check outcomes, gene-model divergence, and Chr1-Chr5 ideogram."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from tair12audit.figures import OKABE_ITO

matplotlib.use("Agg")

TAIR10_LENGTHS_MB: dict[str, float] = {
    "1": 30.427671,
    "2": 19.698289,
    "3": 23.459830,
    "4": 18.585056,
    "5": 26.975502,
}

TAIR10_LANDMARKS_MB: dict[str, list[tuple[float, float, str]]] = {
    "1": [(13.7, 15.9, "CEN1")],
    "2": [(0.0, 0.15, "NOR2"), (2.45, 5.50, "CEN2")],
    "3": [(11.3, 14.3, "CEN3")],
    "4": [(0.0, 0.15, "NOR4"), (1.80, 5.15, "CEN4")],
    "5": [(10.9, 13.3, "CEN5")],
}


def _draw_stacked_bars(
    ax: plt.Axes,
    rows: list[tuple[str, dict[str, Any]]],
    xlim_factor: float = 1.48,
    min_xmax: float = 0.55,
) -> None:
    y_pos = np.arange(len(rows))
    p_unlift = np.array([100.0 * r[1]["unlifted"] / max(r[1]["total"], 1) for r in rows])
    p_ambig = np.array([100.0 * r[1]["ambiguous"] / max(r[1]["total"], 1) for r in rows])
    p_failed = np.array([100.0 * r[1]["lifted_failed_check"] / max(r[1]["total"], 1) for r in rows])

    ax.barh(
        y_pos,
        p_unlift,
        height=0.54,
        color=OKABE_ITO["vermilion"],
        edgecolor="#222222",
        lw=0.6,
        label="Unlifted",
    )
    ax.barh(
        y_pos,
        p_ambig,
        left=p_unlift,
        height=0.54,
        color=OKABE_ITO["orange"],
        edgecolor="#222222",
        lw=0.6,
        label="Ambiguous (multi-target)",
    )
    left_2 = p_unlift + p_ambig
    ax.barh(
        y_pos,
        p_failed,
        left=left_2,
        height=0.54,
        color=OKABE_ITO["purple"],
        edgecolor="#222222",
        lw=0.6,
        label="Lifted, failed sequence/model check",
    )

    totals_non_ok = left_2 + p_failed
    max_x = max(float(np.max(totals_non_ok)) * xlim_factor, min_xmax)
    for idx, (_, d_obj) in enumerate(rows):
        tot = d_obj["total"]
        non_ok = d_obj["non_unambiguous_or_failed"]
        pct = 100.0 * non_ok / max(tot, 1)
        ax.text(
            totals_non_ok[idx] + max_x * 0.022,
            idx,
            f"{pct:.2f}% ({non_ok:,}/{tot:,})",
            va="center",
            ha="left",
            fontsize=8.3,
            color="#111111",
        )

    ax.set_yticks(y_pos, [r[0] for r in rows], fontsize=8.6)
    ax.invert_yaxis()
    ax.set_xlim(0, max_x)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_figure3_coordinates(
    coord_summary: dict[str, Any],
    spatial_tsv: Path,
    out_prefix: Path,
    consequence: dict[str, Any] | None = None,
) -> None:
    """Render Figure 3: liftover checks, model divergence, SNP consequences, and ideogram."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    has_c = consequence is not None
    fig = plt.figure(figsize=(11.8, 11.6 if has_c else 9.0))
    ratios = [1.05, 1.0, 1.62] if has_c else [1.05, 1.62]
    gs = fig.add_gridspec(len(ratios), 1, height_ratios=ratios, hspace=0.42)
    gs_top = gs[0].subgridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.46)
    ax_coord = fig.add_subplot(gs_top[0])
    ax_model = fig.add_subplot(gs_top[1])
    if has_c:
        _plot_consequence_panel(fig.add_subplot(gs[1]), consequence)
    gs_chr = gs[-1].subgridspec(5, 1, hspace=0.42)

    n_geo = coord_summary["geo_beds"]["series_evaluated"]
    coord_rows = [
        ("1001 Genomes SNPs\n(TAIR10 VCF)", coord_summary["snps_1001g"]),
        ("Araport11 nuclear exons", coord_summary["araport11_exons"]),
        ("Araport11 canonical\nGT..AG introns", coord_summary["araport11_gtag_introns"]),
        (f"Deposited GEO BED peaks\n({n_geo} TAIR10 series)", coord_summary["geo_beds"]),
    ]
    _draw_stacked_bars(ax_coord, coord_rows, xlim_factor=1.72, min_xmax=0.72)
    handles, labels = ax_coord.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        frameon=False,
        ncol=3,
        fontsize=8.6,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.965),
    )
    ax_coord.set_xlabel("Non-unambiguous or failed sequence check (%)", fontsize=8.8)
    ax_coord.set_title(
        "A. Interval/point liftover checks (TAIR10 \u2192 Col-CC.v2)",
        loc="left",
        fontweight="bold",
        fontsize=9.9,
    )

    model_rows: list[tuple[str, dict[str, Any]]] = [
        (
            "Chain-lifted Araport11\nCDS vs TAIR12 CDS",
            coord_summary["retained_cds_models_vs_tair12"],
        ),
    ]
    if coord_summary.get("liftoff_genes_vs_tair12"):
        model_rows.append(
            (
                "Liftoff v1.6.3 genes\nvs TAIR12 gene model",
                coord_summary["liftoff_genes_vs_tair12"],
            )
        )
    _draw_stacked_bars(ax_model, model_rows, xlim_factor=1.52, min_xmax=58.0)
    ax_model.set_xlabel("Retained AGIs differing from TAIR12 model (%)", fontsize=8.8)
    ax_model.set_title(
        "B. Lifted Araport11 models vs TAIR12 re-annotation",
        loc="left",
        fontweight="bold",
        fontsize=9.9,
    )

    by_chr: dict[str, list[tuple[float, float]]] = {}
    with spatial_tsv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tot_f = int(row["total_features"])
            if tot_f < 3:
                continue
            mid_mb = 0.5 * (int(row["start_bp"]) + int(row["end_bp"])) / 1e6
            rate_pct = 100.0 * float(row["failure_rate"])
            by_chr.setdefault(row["chrom"], []).append((mid_mb, rate_pct))

    max_mb = 31.0
    for idx_c, ch in enumerate(["1", "2", "3", "4", "5"]):
        ax_c = fig.add_subplot(gs_chr[idx_c])
        chr_len = TAIR10_LENGTHS_MB[ch]
        ax_c.axvspan(0.0, chr_len, color="#F3F4F6", alpha=0.85, zorder=0)
        ax_c.axvline(chr_len, color="#9CA3AF", lw=0.8, ls="--", zorder=1)

        pts = by_chr.get(ch, [])
        if pts:
            xs = np.array([p[0] for p in pts])
            ys = np.array([p[1] for p in pts])
            ax_c.fill_between(
                xs, 0, ys, color=OKABE_ITO["vermilion"], alpha=0.38, step="mid", zorder=3
            )
            ax_c.plot(xs, ys, color=OKABE_ITO["vermilion"], lw=0.95, zorder=4)

        for l_s, l_e, l_name in TAIR10_LANDMARKS_MB.get(ch, []):
            is_nor = "NOR" in l_name
            col_sh = OKABE_ITO["sky"] if is_nor else OKABE_ITO["yellow"]
            ax_c.axvspan(l_s, l_e, color=col_sh, alpha=0.34, zorder=2)
            txt_x = l_e + 0.12 if is_nor else 0.5 * (l_s + l_e)
            txt_ha = "left" if is_nor else "center"
            ax_c.text(
                txt_x,
                104.0,
                l_name,
                ha=txt_ha,
                va="top",
                fontsize=7.3,
                fontweight="bold",
                color="#222222",
                zorder=5,
            )

        ax_c.set_xlim(0, max_mb)
        ax_c.set_ylim(0, 112)
        ax_c.set_yticks([0, 50, 100])
        ax_c.tick_params(axis="y", labelsize=7.5)
        ax_c.spines["top"].set_visible(False)
        ax_c.spines["right"].set_visible(False)
        ax_c.set_ylabel(f"Chr{ch}\n(%)", fontsize=8.3, rotation=0, labelpad=18, va="center")
        if idx_c == 0:
            ax_c.set_title(
                f"{'D' if has_c else 'C'}. Spatial clustering of failed/ambiguous coordinate "
                "lifts along TAIR10 "
                "(100 kb bins; dashed line = TAIR10 telomere)",
                loc="left",
                fontweight="bold",
                fontsize=9.9,
            )
        if idx_c < 4:
            ax_c.tick_params(axis="x", labelbottom=False)
        else:
            ax_c.set_xlabel("TAIR10 chromosome coordinate (Mb)", fontsize=9.0)

    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


CONSEQUENCE_LABELS = (
    ("stop_or_start_change", "Stop/start change"),
    ("splice_site", "Splice site (\u00b12 bp)"),
    ("missense", "Missense"),
    ("synonymous", "Synonymous"),
    ("utr", "UTR"),
    ("noncoding_exon", "Non-coding exon"),
    ("intron", "Intron"),
    ("intergenic", "Intergenic"),
)


def _plot_consequence_panel(ax: plt.Axes, consequence: dict[str, Any]) -> None:
    s = consequence["summary"]
    a = s["araport11_class_counts"]
    b = s["tair12_class_counts"]
    y = np.arange(len(CONSEQUENCE_LABELS))
    va = np.array([a.get(k, 0) for k, _ in CONSEQUENCE_LABELS], dtype=float)
    vb = np.array([b.get(k, 0) for k, _ in CONSEQUENCE_LABELS], dtype=float)
    ax.barh(
        y - 0.2,
        va,
        height=0.38,
        color=OKABE_ITO["sky"],
        edgecolor="#222222",
        lw=0.5,
        label="Araport11 on TAIR10",
    )
    ax.barh(
        y + 0.2,
        vb,
        height=0.38,
        color=OKABE_ITO["vermilion"],
        edgecolor="#222222",
        lw=0.5,
        label="TAIR12 on Col-CC.v2 (lifted)",
    )
    for i in range(len(y)):
        ax.text(
            max(va[i], vb[i]) * 1.12 + 10,
            y[i],
            f"{int(va[i]):,} \u2192 {int(vb[i]):,}",
            va="center",
            fontsize=7.8,
        )
    ax.set_xscale("log")
    ax.set_xlim(50, 4.0e5)
    ax.set_yticks(y, [lab for _, lab in CONSEQUENCE_LABELS], fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlabel(f"1001 Genomes SNPs (n = {s['snps_annotated']:,}; log scale)", fontsize=8.8)
    cc = s["class_changed"]
    pa = s["protein_altering_status_changed"]
    ax.set_title(
        f"C. Most severe SNP consequence: class changed for {100 * cc['proportion']:.1f}% of SNPs; "
        f"protein-altering status changed for {100 * pa['proportion']:.2f}%",
        loc="left",
        fontweight="bold",
        fontsize=9.9,
    )
    ax.legend(frameon=False, fontsize=8.3, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
