"""Figure 4 generator: stale pre-TAIR12 identifier shares across public molecular databases."""

from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Any

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

from tair12audit.databases import DatabaseAuditResult
from tair12audit.figures import OKABE_ITO

matplotlib.use("Agg")


def plot_figure4_databases(
    results: list[DatabaseAuditResult] | list[dict[str, Any]],
    out_prefix: Path,
) -> None:
    """Render Figure 4: dot-and-CI share of stale AGIs (A) and stale class breakdown (B)."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    rows = [asdict(r) if isinstance(r, DatabaseAuditResult) else r for r in results]

    fig, (ax_dot, ax_stack) = plt.subplots(
        1,
        2,
        figsize=(11.8, 4.6),
        gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.42},
    )

    y_pos = np.arange(len(rows))
    labels = []
    for r in rows:
        rel_short = r["release"].split("(")[0].strip()
        if rel_short.lower().startswith(r["resource"].lower()):
            rel_short = rel_short[len(r["resource"]) :].strip()
        if rel_short.lower().startswith("arabidopsis "):
            rel_short = rel_short[len("arabidopsis ") :].strip()
        rel_short = rel_short.replace("Release ", "release ").replace("v12.5 / v12.0", "v12.5")
        labels.append(f"{r['resource']}\n({rel_short})")

    props = np.array([100.0 * r["stale_wilson_95ci"]["proportion"] for r in rows])
    ci_lo = np.array([100.0 * r["stale_wilson_95ci"]["ci_low"] for r in rows])
    ci_hi = np.array([100.0 * r["stale_wilson_95ci"]["ci_high"] for r in rows])

    # Panel A: Cleveland dot plot with Wilson 95% CIs + TAIR12 coverage gap
    ax_dot.hlines(y_pos, 0.0, props, color="#CBD5E1", lw=1.6, zorder=1)
    ax_dot.errorbar(
        props,
        y_pos,
        xerr=[props - ci_lo, ci_hi - props],
        fmt="o",
        color=OKABE_ITO["vermilion"],
        ecolor="#111111",
        elinewidth=1.3,
        capsize=3.5,
        markersize=7.5,
        zorder=3,
        label="Retired / reassigned / merged in TAIR12 (95% CI)",
    )

    max_x = max(float(np.max(ci_hi)) * 1.48, 25.0)
    for idx, r in enumerate(rows):
        tot = r["total_nuclear_agis"]
        st = r["n_stale_pre_tair12"]
        pct = 100.0 * r["stale_wilson_95ci"]["proportion"]
        ax_dot.text(
            ci_hi[idx] + max_x * 0.022,
            idx,
            f"{pct:.2f}% ({st:,} / {tot:,})",
            va="center",
            ha="left",
            fontsize=8.5,
            color="#111111",
        )

    ax_dot.set_yticks(y_pos, labels, fontsize=8.7)
    ax_dot.invert_yaxis()
    ax_dot.set_xlim(0, max_x)
    ax_dot.set_xlabel("Share of nuclear gene entries stale in TAIR12 (%)", fontsize=9.0)
    ax_dot.set_title(
        "A. Stale pre-TAIR12 AGI share by public resource",
        loc="left",
        fontweight="bold",
        fontsize=10.0,
    )
    ax_dot.grid(axis="x", color="#E5E7EB", lw=0.7, ls=":")
    ax_dot.spines["top"].set_visible(False)
    ax_dot.spines["right"].set_visible(False)

    # Panel B: Absolute counts of non-TAIR12 entries by transition class
    c_ret = np.array([r["n_retired"] for r in rows], dtype=float)
    c_rea = np.array([r["n_reassigned"] for r in rows], dtype=float)
    c_mrg = np.array([r["n_merged"] + r["n_split"] for r in rows], dtype=float)
    c_leg = np.array([r["n_not_found"] for r in rows], dtype=float)

    ax_stack.barh(
        y_pos,
        c_ret,
        height=0.55,
        color=OKABE_ITO["vermilion"],
        edgecolor="#222222",
        lw=0.6,
        label="Retired in TAIR12",
    )
    ax_stack.barh(
        y_pos,
        c_rea,
        left=c_ret,
        height=0.55,
        color=OKABE_ITO["orange"],
        edgecolor="#222222",
        lw=0.6,
        label="Reassigned to repeat / rRNA",
    )
    left_2 = c_ret + c_rea
    ax_stack.barh(
        y_pos,
        c_mrg,
        left=left_2,
        height=0.55,
        color=OKABE_ITO["purple"],
        edgecolor="#222222",
        lw=0.6,
        label="Merged / split",
    )
    left_3 = left_2 + c_mrg
    ax_stack.barh(
        y_pos,
        c_leg,
        left=left_3,
        height=0.55,
        color=OKABE_ITO["grey"],
        edgecolor="#222222",
        lw=0.6,
        label="Legacy pre-Araport11 (in neither)",
    )

    tot_absent = left_3 + c_leg
    max_cnt = max(float(np.max(tot_absent)) * 1.48, 1000.0)
    for idx, r in enumerate(rows):
        n_abs = int(tot_absent[idx])
        n_new = int(r["n_new_in_tair12"])
        ax_stack.text(
            tot_absent[idx] + max_cnt * 0.016,
            idx,
            f"{n_abs:,} absent (new TAIR12: {n_new})",
            va="center",
            ha="left",
            fontsize=8.1,
            color="#222222",
        )

    ax_stack.set_yticks(y_pos, [r["resource"] for r in rows], fontsize=8.7)
    ax_stack.invert_yaxis()
    ax_stack.set_xlim(0, max_cnt)
    ax_stack.set_xlabel("Count of database AGIs absent from TAIR12", fontsize=9.0)
    ax_stack.set_title(
        "B. Composition of non-TAIR12 entries & TAIR12 uptake",
        loc="left",
        fontweight="bold",
        fontsize=10.0,
    )
    handles_b, labels_b = ax_stack.get_legend_handles_labels()
    fig.legend(
        handles_b,
        labels_b,
        frameon=False,
        fontsize=8.3,
        ncol=4,
        loc="upper center",
        bbox_to_anchor=(0.50, 1.06),
    )
    ax_stack.spines["top"].set_visible(False)
    ax_stack.spines["right"].set_visible(False)

    fig.savefig(out_prefix.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(out_prefix.with_suffix(".png"), dpi=220, bbox_inches="tight")
    plt.close(fig)
