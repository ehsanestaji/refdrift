"""Publication figure generators (Okabe-Ito palette, TrueType fonttype=42)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, PathPatch
from matplotlib.path import Path as MplPath

matplotlib.use("Agg")
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

# Okabe-Ito colorblind-safe palette
OKABE_ITO = {
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "green": "#009E73",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "grey": "#666666",
    "lightgrey": "#D9D9D9",
}


def _ribbon_patch(
    x0: float,
    y0_bot: float,
    y0_top: float,
    x1: float,
    y1_bot: float,
    y1_top: float,
    color: str,
    alpha: float = 0.48,
) -> PathPatch:
    xm = 0.5 * (x0 + x1)
    verts = [
        (x0, y0_bot),
        (xm, y0_bot),
        (xm, y1_bot),
        (x1, y1_bot),
        (x1, y1_top),
        (xm, y1_top),
        (xm, y0_top),
        (x0, y0_top),
        (x0, y0_bot),
    ]
    codes = [
        MplPath.MOVETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]
    return PathPatch(MplPath(verts, codes), facecolor=color, edgecolor="none", alpha=alpha)


def plot_figure1_alluvial(flows: dict[tuple[str, str], int], out_prefix: Path) -> None:
    """Render Figure 1: Araport11 -> TAIR12 nuclear AGI alluvial diagram."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    left_order = [
        ("protein_coding", "Protein-coding\n(Araport11)", OKABE_ITO["blue"]),
        ("ncRNA", "Non-coding RNA\n(Araport11)", OKABE_ITO["sky"]),
        ("pseudogene_or_te", "Pseudogene / TE gene\n(Araport11)", OKABE_ITO["orange"]),
        ("absent_in_araport11", "Absent in Araport11\n(New in TAIR12)", OKABE_ITO["green"]),
    ]
    right_order = [
        ("unchanged", "Unchanged gene model", OKABE_ITO["blue"]),
        ("model_changed_utr_isoform", "Model changed (UTR / isoform only)", OKABE_ITO["sky"]),
        ("model_changed_cds_biotype", "Model changed (CDS or biotype)", OKABE_ITO["purple"]),
        ("reassigned", "Reassigned to repeat / rRNA", OKABE_ITO["orange"]),
        ("retired_or_merged", "Retired / merged AGI", OKABE_ITO["vermilion"]),
        ("new_in_tair12", "New nuclear AGI in TAIR12", OKABE_ITO["green"]),
    ]

    norm_flows: dict[tuple[str, str], int] = {}
    for (src, tgt), val in flows.items():
        if val <= 0:
            continue
        if tgt in {"retired", "merged", "split"}:
            rtgt = "retired_or_merged"
        elif tgt.startswith("new_in_tair12"):
            rtgt = "new_in_tair12"
        else:
            rtgt = tgt
        norm_flows[(src, rtgt)] = norm_flows.get((src, rtgt), 0) + val

    left_totals = {
        k: sum(v for (s, _), v in norm_flows.items() if s == k) for k, _, _ in left_order
    }
    right_totals = {
        k: sum(v for (_, t), v in norm_flows.items() if t == k) for k, _, _ in right_order
    }
    grand_total = sum(left_totals.values())
    gap = grand_total * 0.035

    def stack_positions(
        order: list[tuple[str, str, str]],
        totals: dict[str, int],
    ) -> dict[str, tuple[float, float, str, str]]:
        pos: dict[str, tuple[float, float, str, str]] = {}
        cur = 0.0
        for key, label, col in reversed(order):
            h = float(totals.get(key, 0))
            if h <= 0:
                continue
            pos[key] = (cur, cur + h, label, col)
            cur += h + gap
        return pos

    l_pos = stack_positions(left_order, left_totals)
    r_pos = stack_positions(right_order, right_totals)
    max_y = max(
        max((v[1] for v in l_pos.values()), default=1.0),
        max((v[1] for v in r_pos.values()), default=1.0),
    )

    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    x_left, x_right, bar_w = 0.24, 0.72, 0.032

    l_cursors = {k: v[1] for k, v in l_pos.items()}
    r_cursors = {k: v[1] for k, v in r_pos.items()}

    for l_key, _, l_col in left_order:
        if l_key not in l_pos:
            continue
        for r_key, _, r_col in right_order:
            val = norm_flows.get((l_key, r_key), 0)
            if val <= 0 or r_key not in r_pos:
                continue
            y0_top = l_cursors[l_key]
            y0_bot = y0_top - val
            l_cursors[l_key] = y0_bot

            y1_top = r_cursors[r_key]
            y1_bot = y1_top - val
            r_cursors[r_key] = y1_bot

            ribbon_col = (
                r_col if r_key in {"retired_or_merged", "reassigned", "new_in_tair12"} else l_col
            )
            ax.add_patch(
                _ribbon_patch(x_left + bar_w, y0_bot, y0_top, x_right, y1_bot, y1_top, ribbon_col)
            )

    for key, (y0, y1, label, col) in l_pos.items():
        ax.bar(
            x_left + bar_w / 2,
            y1 - y0,
            width=bar_w,
            bottom=y0,
            color=col,
            edgecolor="#222222",
            lw=0.7,
        )
        ym = 0.5 * (y0 + y1)
        ax.text(
            x_left - 0.012,
            ym,
            f"{label}\n(n = {left_totals[key]:,})",
            ha="right",
            va="center",
            fontsize=9.2,
            color="#111111",
        )

    for key, (y0, y1, label, col) in r_pos.items():
        ax.bar(
            x_right + bar_w / 2,
            y1 - y0,
            width=bar_w,
            bottom=y0,
            color=col,
            edgecolor="#222222",
            lw=0.7,
        )
        ym = 0.5 * (y0 + y1)
        ax.text(
            x_right + bar_w + 0.012,
            ym,
            f"{label} (n = {right_totals[key]:,})",
            ha="left",
            va="center",
            fontsize=9.2,
            color="#111111",
        )

    ax.text(
        x_left + bar_w / 2,
        max_y * 1.03,
        "Araport11 (TAIR10)",
        ha="center",
        va="bottom",
        fontsize=11,
        fontweight="bold",
    )
    ax.text(
        x_right + bar_w / 2,
        max_y * 1.03,
        "TAIR12 (Col-CC.v2)",
        ha="center",
        va="bottom",
        fontsize=11,
        fontweight="bold",
    )

    ax.set_xlim(0.0, 1.06)
    ax.set_ylim(-max_y * 0.02, max_y * 1.10)
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_figure2_gene_lists(
    report: dict[str, Any],
    out_prefix: Path,
    pilot_label: bool = True,
    robustness: dict[str, Any] | None = None,
) -> None:
    """Render Figure 2: 4-panel gene-list exposure summary."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    stats = report["killtest_statistics"]
    denom = report["corpus_denominators"]

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2))
    ax_yr, ax_comp = axes[0]
    ax_col, ax_flow = axes[1]

    # Panel A: By publication year with Wilson 95% CIs
    by_year = stats["by_year"]
    yrs = sorted(int(y) for y in by_year)
    props = [100.0 * by_year[str(y)]["proportion"] for y in yrs]
    lows = [100.0 * (by_year[str(y)]["proportion"] - by_year[str(y)]["ci_low"]) for y in yrs]
    highs = [100.0 * (by_year[str(y)]["ci_high"] - by_year[str(y)]["proportion"]) for y in yrs]
    totals = [by_year[str(y)]["total"] for y in yrs]

    ax_yr.errorbar(
        yrs,
        props,
        yerr=[lows, highs],
        fmt="o",
        color=OKABE_ITO["blue"],
        ecolor=OKABE_ITO["grey"],
        elinewidth=1.2,
        capsize=3,
        markersize=5.5,
        label="Observed list share (95% Wilson CI)",
    )
    trend = stats.get("year_logistic_trend", {})
    if trend.get("slope_log_odds_per_year") is not None and yrs:
        xs = np.linspace(min(yrs), max(yrs), 100)
        eta = float(trend["intercept_log_odds"]) + float(trend["slope_log_odds_per_year"]) * (
            xs - 2010.0
        )
        curve = 100.0 / (1.0 + np.exp(-eta))
        ax_yr.plot(xs, curve, "--", color=OKABE_ITO["vermilion"], lw=1.6, label="Logistic trend")

    ci_hi_vals = [100.0 * by_year[str(y)]["ci_high"] for y in yrs]
    ci_lo_vals = [100.0 * by_year[str(y)]["ci_low"] for y in yrs]
    for y_val, lo_v, hi_v, n_val in zip(yrs, ci_lo_vals, ci_hi_vals, totals, strict=True):
        x_txt = y_val - 0.14 if y_val == min(yrs) else float(y_val)
        if hi_v < 92.0:
            ax_yr.text(
                x_txt,
                hi_v + 2.4,
                f"n={n_val}",
                ha="center",
                va="bottom",
                fontsize=7.0,
                color="#333333",
            )
        else:
            ax_yr.text(
                y_val,
                max(lo_v - 2.5, 4.0),
                f"n={n_val}",
                ha="center",
                va="top",
                fontsize=7.5,
                color="#333333",
            )

    ax_yr.set_ylim(-4, 112)
    ax_yr.set_xlabel("Publication year")
    ax_yr.set_ylabel("Affected gene lists (%)")
    ax_yr.set_title(
        "A. List exposure across publication years", loc="left", fontweight="bold", fontsize=10.5
    )
    ax_yr.legend(frameon=False, fontsize=8.5, loc="upper right")

    # Panel B: Unit comparison (per-gene vs per-list primary-ID vs per-list all vs per-paper)
    units = [
        ("Per gene\nentry", stats["per_gene_entry_affected_wilson"], OKABE_ITO["sky"]),
        ("Per list\n(primary ID)", stats["per_primary_id_list_affected_wilson"], OKABE_ITO["blue"]),
        ("Per list\n(all columns)", stats["per_list_affected_wilson"], OKABE_ITO["purple"]),
        ("Per paper\nwith lists", stats["per_paper_affected_wilson"], OKABE_ITO["vermilion"]),
    ]
    if robustness is not None:
        units.insert(
            2,
            (
                "Curated list\n(\u2264500, dedup.)",
                robustness["deduplicated_curated_lists"]["wilson"],
                OKABE_ITO["green"],
            ),
        )
    x_pos = np.arange(len(units))
    u_vals = [100.0 * u[1]["proportion"] for u in units]
    u_lo = [100.0 * (u[1]["proportion"] - u[1]["ci_low"]) for u in units]
    u_hi = [100.0 * (u[1]["ci_high"] - u[1]["proportion"]) for u in units]

    bars = ax_comp.bar(
        x_pos, u_vals, width=0.55, color=[u[2] for u in units], edgecolor="#222222", lw=0.7
    )
    ax_comp.errorbar(
        x_pos,
        u_vals,
        yerr=[u_lo, u_hi],
        fmt="none",
        ecolor="#222222",
        capsize=3.5,
        lw=1.2,
        label="95% Wilson CI",
    )
    for idx, (_, d_obj, _) in enumerate(units):
        top_y = 100.0 * d_obj["ci_high"] + 2.5
        ax_comp.text(
            idx,
            top_y,
            f"{d_obj['successes']:,}/{d_obj['total']:,}\n({100.0 * d_obj['proportion']:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=7.8,
        )
    ax_comp.set_xticks(x_pos, [u[0] for u in units], fontsize=8.2)
    ax_comp.set_ylim(0, 105)
    ax_comp.set_ylabel("Share with stale TAIR12 AGI (%)")
    ax_comp.set_title("B. Exposure by reporting unit", loc="left", fontweight="bold", fontsize=10.5)
    ax_comp.legend(frameon=False, fontsize=8.5, loc="upper left")
    _ = bars

    # Panel C: affected share by list size (falls back to class breakdown without robustness data)
    if robustness is not None:
        _plot_size_strata(ax_col, robustness)
    else:
        _plot_class_breakdown(ax_col, stats["class_entry_totals"])

    # Panel D: Flow diagram of denominators
    ax_flow.axis("off")
    ax_flow.set_title("D. Literature sampling flow", loc="left", fontweight="bold", fontsize=10.5)
    d_stats = stats["denominators"]
    steps_flow = [
        f"Europe PMC OA hits (2010\u20132026): {denom['total_epmc_hits_across_years']:,}",
        (
            f"Articles sampled & downloaded: "
            f"{denom['archives_downloaded']:,} / {denom['papers_attempted']:,}"
        ),
        f"Articles with \u22651 nuclear gene list: {denom['papers_with_qualifying_lists']:,}",
        (
            f"Qualifying gene lists (\u226510 AGIs): {d_stats['lists']:,} "
            f"({d_stats['primary_id_lists']:,} primary-ID)"
        ),
        (
            f"Nuclear AGI entries evaluated: {d_stats['nuclear_agi_entries_in_lists']:,} "
            f"(+{d_stats['organellar_agi_entries_excluded']:,} organellar excl.)"
        ),
    ]
    ys = np.linspace(0.84, 0.12, len(steps_flow))
    for i, (txt, yv) in enumerate(zip(steps_flow, ys, strict=True)):
        box = FancyBboxPatch(
            (0.04, yv - 0.065),
            0.92,
            0.12,
            boxstyle="round,pad=0.015,rounding_size=0.02",
            facecolor="#F6F8FA",
            edgecolor=OKABE_ITO["blue"],
            lw=1.0,
        )
        ax_flow.add_patch(box)
        ax_flow.text(0.50, yv - 0.005, txt, ha="center", va="center", fontsize=8.6, color="#111111")
        if i + 1 < len(ys):
            ax_flow.annotate(
                "",
                xy=(0.50, ys[i + 1] + 0.06),
                xytext=(0.50, yv - 0.07),
                arrowprops={"arrowstyle": "->", "color": OKABE_ITO["grey"], "lw": 1.2},
            )

    if pilot_label:
        fig.suptitle(
            "Day 1 Pilot Draft (n = 61 lists across 8 papers; pre-OSF confirmatory sample pending)",
            fontsize=10.5,
            color="#444444",
            y=0.995,
        )

    fig.tight_layout(rect=(0, 0, 1, 0.975 if pilot_label else 1.0))
    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)


def _plot_size_strata(ax: plt.Axes, robustness: dict[str, Any]) -> None:
    strata = robustness["size_strata"]
    labels = list(strata)
    vals = [100.0 * strata[k]["proportion"] for k in labels]
    lo = [100.0 * (strata[k]["proportion"] - strata[k]["ci_low"]) for k in labels]
    hi = [100.0 * (strata[k]["ci_high"] - strata[k]["proportion"]) for k in labels]
    x = np.arange(len(labels))
    ax.bar(x, vals, width=0.58, color=OKABE_ITO["blue"], edgecolor="#222222", lw=0.7)
    ax.errorbar(x, vals, yerr=[lo, hi], fmt="none", ecolor="#222222", capsize=3.5, lw=1.1)
    for i, k in enumerate(labels):
        d = strata[k]
        ax.text(
            i,
            100.0 * d["ci_high"] + 2.5,
            f"{d['successes']:,}/{d['total']:,}",
            ha="center",
            va="bottom",
            fontsize=8.0,
        )
    pretty_bins = {
        "1000-4999": "1,000\u20134,999",
        ">=5000": "\u22655,000",
    }
    ax.set_xticks(
        x,
        [pretty_bins.get(k, k.replace("-", "\u2013")) for k in labels],
        fontsize=8.5,
    )
    ax.set_xlabel("Nuclear AGIs per list")
    ax.set_ylabel("Affected gene lists (%)")
    ax.set_ylim(0, 112)
    ax.set_title(
        "C. Exposure by list size (95% Wilson CI)", loc="left", fontweight="bold", fontsize=10.5
    )


def _plot_class_breakdown(ax: plt.Axes, cls_totals: dict[str, int]) -> None:
    cat_items = [
        ("Retired AGI", cls_totals.get("retired", 0), OKABE_ITO["vermilion"]),
        ("Reassigned\n(repeat/rRNA)", cls_totals.get("reassigned", 0), OKABE_ITO["orange"]),
        (
            "Merged / split",
            cls_totals.get("merged", 0) + cls_totals.get("split", 0),
            OKABE_ITO["purple"],
        ),
        ("Not in A11/T12", cls_totals.get("not_found", 0), OKABE_ITO["grey"]),
        ("New in TAIR12", cls_totals.get("new_in_tair12", 0), OKABE_ITO["green"]),
    ]
    y_pos = np.arange(len(cat_items))
    c_vals = [c[1] for c in cat_items]
    ax.barh(
        y_pos, c_vals, height=0.55, color=[c[2] for c in cat_items], edgecolor="#222222", lw=0.7
    )
    max_c = max(max(c_vals, default=1), 10)
    for idx, val in enumerate(c_vals):
        ax.text(val + max_c * 0.02, idx, f"{val:,}", va="center", ha="left", fontsize=8.5)
    ax.set_yticks(y_pos, [c[0] for c in cat_items], fontsize=8.8)
    ax.set_xlim(0, max_c * 1.22)
    ax.set_xlabel("Nuclear AGI occurrences in sampled lists")
    ax.set_title(
        "C. Non-retained AGI occurrences by class", loc="left", fontweight="bold", fontsize=10.5
    )
