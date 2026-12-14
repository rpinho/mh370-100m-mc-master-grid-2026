"""Render fig1_mh370_100m_priority_squares.png in byrohan/earhart top7.png ultra-clean visual style."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from .arc_grid import BLOCK_CELLS, CELL_NM, D_MIN_NM, S_MIN_NM


def plot_priority_squares(root_dir: Path) -> Path:
    res_dir = root_dir / "results"
    fig_dir = root_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = json.load(open(res_dir / "master_grid_results.json"))
    z = np.load(res_dir / "master_grid_2x2nm.npz")

    s_edges = z["s_edges"].astype(float)
    d_edges = z["d_edges"].astype(float)
    s_ctr = 0.5 * (s_edges[:-1] + s_edges[1:])
    d_ctr = 0.5 * (d_edges[:-1] + d_edges[1:])
    post = z["post_base"].astype(float)
    pod = z["pod_total_ind"].astype(float)
    lat_grid = z["lat_grid"].astype(float)

    fig = plt.figure(figsize=(15.0, 10.6), dpi=160)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1.05, 1.0], wspace=0.22, hspace=0.28)
    ax = fig.add_subplot(gs[:, 0])
    ax_bar = fig.add_subplot(gs[0, 1])
    ax_viirs = fig.add_subplot(gs[1, 1])

    # --- LEFT PANEL: Expanded Zero-Truncation 10 x 10 NM Priority Squares Map ---
    ax.set_facecolor("#f7f9fc")
    ext = [d_edges[0], d_edges[-1], s_edges[0], s_edges[-1]]

    vmax = float(np.quantile(post[post > 0], 0.996))
    show = np.ma.masked_less(post, vmax * 0.02)
    ax.imshow(
        show,
        origin="lower",
        extent=ext,
        cmap="BuPu",
        alpha=0.92,
        vmin=0.0,
        vmax=vmax,
        aspect="auto",
        interpolation="nearest",
        zorder=1,
    )

    DD, SS = np.meshgrid(d_ctr, s_ctr)
    ax.contourf(DD, SS, pod, levels=[0.35, 1.05], colors=["#9aa3ab"], alpha=0.52, zorder=2)
    ax.contour(DD, SS, pod, levels=[0.35], colors=["#636c73"], linewidths=0.7, zorder=2.5)
    ax.axvline(0.0, color="#c0392b", ls="--", lw=1.4, alpha=0.85, zorder=3)

    arc_lat_along = lat_grid[:, np.argmin(np.abs(d_ctr))]
    for target_lat in (-38.0, -37.0, -36.0, -35.0, -34.0, -33.0, -32.0, -31.0, -30.0):
        idx_l = int(np.argmin(np.abs(arc_lat_along - target_lat)))
        s_l = s_ctr[idx_l]
        ax.plot([-78, -70], [s_l, s_l], color="#555", lw=0.8, zorder=3)
        ax.text(-77.5, s_l + 4.0, f"{abs(target_lat):.0f}°S", fontsize=8.2, color="#333", fontweight="bold", zorder=4)

    ax.text(
        10.0,
        -195.0,
        "already searched\nby sonar\n(ATSB + OI 2018\n+ OI 2025–26)",
        color="#3f474d",
        fontsize=8.8,
        ha="center",
        va="center",
        style="italic",
        bbox=dict(fc="#f7f9fc", ec="none", alpha=0.68, pad=2.0),
        zorder=4,
    )

    top10 = summary["top10_priority_squares_baseline"]
    coord_lines = ["Rank  Center (Lat, Lon)     d_Arc7   Post%   Fork"]
    for r in top10:
        s0 = S_MIN_NM + r["block_si"] * (BLOCK_CELLS * CELL_NM)
        d0 = D_MIN_NM + r["block_di"] * (BLOCK_CELLS * CELL_NM)
        is_b = r["fork_b_share_pct"] > 50.0
        ec = "#0b5394" if is_b else "#10243d"
        ax.add_patch(Rectangle((d0, s0), 10.0, 10.0, fill=False, ec=ec, lw=2.0, zorder=5))
        ax.text(
            d0 + 5.0,
            s0 + 5.0,
            str(r["rank"]),
            color=ec,
            fontsize=8.2,
            fontweight="bold",
            ha="center",
            va="center",
            bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.2),
            zorder=6,
        )
        tag = f"B({r['fork_b_share_pct']:.0f}%)" if is_b else f"A({r['fork_a_share_pct']:.0f}%)"
        coord_lines.append(
            f" #{r['rank']:<2d}  {abs(r['center_lat']):5.2f}°S, {r['center_lon']:5.2f}°E  {r['d_cross_nm']:+5.0f}NM  {r['post_prob_pct']:4.2f}%  {tag}"
        )

    ax.text(
        0.985,
        0.022,
        "\n".join(coord_lines),
        transform=ax.transAxes,
        fontsize=7.2,
        family="monospace",
        ha="right",
        va="bottom",
        bbox=dict(fc="white", ec="#888", alpha=0.93, pad=4.0),
        zorder=8,
    )

    ax.plot([-68, -48], [-325, -325], color="k", lw=2.8, zorder=7)
    ax.text(-58, -312, "20 NM", ha="center", fontsize=8.5, fontweight="bold", zorder=7)

    pdet_base = 100.0 * summary["p_det_total_summary"]["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ALL_terrain_degraded"]
    top10_cum = summary["top10_cumulative_post_pct_baseline"]
    ax.set_xlim(-80, 138)
    ax.set_ylim(-355, 505)
    ax.set_xlabel("Cross-Arc Distance from 7th Arc (NM, + = SE toward Australia)", fontsize=10)
    ax.set_ylabel("Along-Arc Distance along 7th Arc (NM, 0 = 35.0°S, + = NE)", fontsize=10)
    ax.set_title(
        f"MH370 Top 10 Priority Squares (each 10 × 10 NM = 343 km²)\n"
        f"100M-Sample Zero-Truncation Posterior (P_det_total = {pdet_base:.1f}% | Top-10 = {top10_cum:.1f}%)",
        fontsize=10.5,
        fontweight="bold",
    )

    # --- TOP-RIGHT PANEL: Cumulative P_det_total Comparison ---
    ps = summary["p_det_total_summary"]
    labels = [
        "ATSB Phase-2\n(5m Mosaic)",
        "+ OI 2018\n(Pixel-Exact)",
        "+ OI 2025–26\n(Terrain POD)",
        "All Searches\n(Naive Flat POD)",
        "Fork A Only\n(Spiral Dive)",
        "Fork B Only\n(Glide Escape)",
        "VIIRS ON\n(Ulich 37.4°S)",
    ]
    vals = [
        100.0 * ps["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ATSB_only"],
        100.0 * ps["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ATSB_plus_OI2018"],
        100.0 * ps["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ALL_terrain_degraded"],
        100.0 * ps["baseline_ForkAB_75_25_VIIRS_OFF"]["P_det_ALL_flat_POD_naive"],
        100.0 * ps["ForkA_Unpiloted_Only"]["P_det_ALL_terrain_degraded"],
        100.0 * ps["ForkB_ControlledGlide_Only"]["P_det_ALL_terrain_degraded"],
        100.0 * ps["UlichBodin_VIIRS_ON_Full_w1.0"]["P_det_ALL_terrain_degraded"],
    ]
    colors = ["#7f8c8d", "#5d6d7e", "#10243d", "#aab7b8", "#6c3483", "#0b5394", "#c0392b"]
    y_pos = np.arange(len(labels))
    bars = ax_bar.barh(y_pos, vals, color=colors, edgecolor="#222", linewidth=0.6, height=0.62)
    ax_bar.axvline(31.0, color="#d35400", ls=":", lw=1.4, label="Earhart benchmark (31%)")
    for b, v in zip(bars, vals):
        ax_bar.text(v + 1.2, b.get_y() + b.get_height() / 2.0, f"{v:.1f}%", va="center", fontsize=8.5, fontweight="bold")
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(labels, fontsize=8.2)
    ax_bar.invert_yaxis()
    ax_bar.set_xlim(0, 105)
    ax_bar.set_xlabel("Cumulative Probability of Detection P_det_total (%)", fontsize=9)
    ax_bar.set_title("Cumulative Prior-Search Detection Probability\n(MH370 Analog of byrohan/earhart 31%)", fontsize=10, fontweight="bold")
    ax_bar.legend(loc="lower right", fontsize=8)
    ax_bar.grid(axis="x", alpha=0.25)

    # --- BOTTOM-RIGHT PANEL: Along-Arc Posterior Profile (VIIRS OFF vs VIIRS ON) ---
    post_viirs = z["post_viirs_full"].astype(float)
    prof_base = 100.0 * post.sum(axis=1)
    prof_viirs = 100.0 * post_viirs.sum(axis=1)
    ax_viirs.plot(arc_lat_along, prof_base, color="#10243d", lw=2.0, label="Baseline (VIIRS OFF, Fork A+B)")
    ax_viirs.fill_between(arc_lat_along, 0, prof_base, color="#6c3483", alpha=0.18)
    ax_viirs.plot(arc_lat_along, prof_viirs, color="#c0392b", lw=1.8, ls="--", label="Sensitivity (Ulich/Bodin VIIRS ON, 37.36°S)")
    ax_viirs.axvline(-37.36, color="#c0392b", ls=":", lw=1.1, alpha=0.7)
    ax_viirs.set_xlim(-39.5, -29.2)
    ax_viirs.set_xlabel("Latitude along 7th Arc (°S)", fontsize=9)
    ax_viirs.set_ylabel("Post-Search Posterior per 2 NM Bin (%)", fontsize=8.5)
    ax_viirs.set_title("Sensitivity: With vs Without Ulich/Bodin 18:55:37Z VIIRS Fix", fontsize=10, fontweight="bold")
    ax_viirs.legend(loc="upper left", fontsize=8)
    ax_viirs.grid(alpha=0.25)

    out_path = fig_dir / "fig1_mh370_100m_priority_squares.png"
    fig.savefig(out_path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {out_path}", flush=True)
    return out_path


if __name__ == "__main__":
    plot_priority_squares(Path(__file__).resolve().parents[2])
