#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate brightened Nature Chemistry-inspired 2D/3D PCA-Tor figures.

The script only reads archived PCA/TPC scores and the frozen 6+24 mapping. It
never recomputes PCA, K-means, or conformer selection.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

PALETTE = {
    "candidate": "#A8B6C3",
    "anchor": "#A7C8E6",
    "fill": "#C99A52",
    "rerun": "#C35D60",
    "grid": "#EEF1F4",
    "axis": "#4A4A4A",
    "text": "#222222",
    "legend_edge": "#CDD3D9",
}
VIEW_ELEV = 20
VIEW_AZIM = -63


def load_data(input_dir: Path):
    feature = pd.read_csv(input_dir / "feature_table.csv")
    coord = pd.read_csv(input_dir / "coordinate_pca_variance.csv")
    tors = pd.read_csv(input_dir / "torsion_pca_variance.csv")
    mapping = pd.read_csv(input_dir / "conformer_mapping.csv")
    mapping = mapping.rename(columns={"Original_MOE_Conformer_ID": "Conformer_ID"})
    candidate = feature[(feature["dE"] <= 5.0) & (feature["Clash_count"] == 0)].copy()
    ids = mapping["Conformer_ID"].astype(int).tolist()
    selected = candidate[candidate["Conformer_ID"].isin(ids)].merge(
        mapping[["Conformer_ID", "Selection_stage", "Included_in_minimum13_rerun_package"]],
        on="Conformer_ID", how="left"
    )
    anchors = selected[selected["Selection_stage"].str.contains("anchor", case=False, na=False)].copy()
    fills = selected[~selected["Conformer_ID"].isin(anchors["Conformer_ID"])].copy()
    rerun = selected[selected["Included_in_minimum13_rerun_package"] == True].copy()
    if len(candidate) != 947 or len(selected) != 30 or len(anchors) != 6 or len(fills) != 24:
        raise ValueError("Unexpected candidate or selected-set counts.")
    return candidate, selected, anchors, fills, rerun, coord, tors


def explained(label: str, df: pd.DataFrame, key: str) -> float:
    return float(df.loc[df[key] == label, "Explained_variance_ratio"].iloc[0] * 100)


def configure():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "axes.titlesize": 8.4,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 7.0,
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "axes.linewidth": 0.55,
        "xtick.major.width": 0.45,
        "ytick.major.width": 0.45,
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })


def clean_2d(ax):
    ax.set_facecolor("white")
    ax.grid(True, color=PALETTE["grid"], linewidth=0.35, alpha=0.95)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(PALETTE["axis"])
    ax.spines["bottom"].set_color(PALETTE["axis"])
    ax.tick_params(colors=PALETTE["axis"], width=0.45, length=2.4)


def clean_3d(ax):
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        try:
            axis.pane.set_facecolor((1, 1, 1, 1))
            axis.pane.set_edgecolor((0.84, 0.86, 0.89, 1))
            axis._axinfo["grid"]["color"] = (0.91, 0.93, 0.95, 1)
            axis._axinfo["grid"]["linewidth"] = 0.35
        except Exception:
            pass
    ax.tick_params(colors=PALETTE["axis"], pad=0, labelsize=6.8)
    try:
        ax.set_box_aspect((1.15, 1.0, 0.84))
    except Exception:
        pass
    ax.view_init(elev=VIEW_ELEV, azim=VIEW_AZIM)


def handles(include_rerun=False):
    h = [
        Line2D([0], [0], marker="o", linestyle="None", markerfacecolor=PALETTE["candidate"],
               markeredgecolor="none", markersize=4.2, alpha=0.75,
               label="Prefiltered candidates (n=947)"),
        Line2D([0], [0], marker="D", linestyle="None", markerfacecolor=PALETTE["anchor"],
               markeredgecolor="white", markeredgewidth=0.4, markersize=5.3,
               label="Pair-aware anchors (n=6)"),
        Line2D([0], [0], marker="o", linestyle="None", markerfacecolor=PALETTE["fill"],
               markeredgecolor="white", markeredgewidth=0.4, markersize=5.3,
               label="PCA-Tor representatives (n=24)"),
    ]
    if include_rerun:
        h.append(Line2D([0], [0], marker="o", linestyle="None", markerfacecolor="none",
                        markeredgecolor=PALETTE["rerun"], markeredgewidth=0.85,
                        markersize=5.8, label="Rerun/rescue subset"))
    return h


def plot_2d(ax, candidate, anchors, fills, rerun, x, y, xlabel, ylabel, title, overlay=False):
    clean_2d(ax)
    ax.scatter(candidate[x], candidate[y], s=4.7, c=PALETTE["candidate"], alpha=0.45,
               linewidths=0, rasterized=True, zorder=1)
    ax.scatter(fills[x], fills[y], s=18.5, c=PALETTE["fill"], marker="o",
               edgecolors="white", linewidths=0.42, alpha=0.99, zorder=3)
    ax.scatter(anchors[x], anchors[y], s=30.5, c=PALETTE["anchor"], marker="D",
               edgecolors="white", linewidths=0.45, alpha=0.99, zorder=4)
    if overlay:
        ax.scatter(rerun[x], rerun[y], s=36.5, facecolors="none", edgecolors=PALETTE["rerun"],
                   marker="o", linewidths=0.80, zorder=5)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", pad=5, fontweight="bold", color=PALETTE["text"])


def plot_3d(ax, candidate, anchors, fills, x, y, z, xlabel, ylabel, zlabel, title):
    clean_3d(ax)
    ax.scatter(candidate[x], candidate[y], candidate[z], s=2.9, c=PALETTE["candidate"],
               alpha=0.24, linewidths=0, depthshade=False, rasterized=True)
    ax.scatter(fills[x], fills[y], fills[z], s=15.8, c=PALETTE["fill"], marker="o",
               edgecolors="white", linewidths=0.28, alpha=0.99, depthshade=False)
    ax.scatter(anchors[x], anchors[y], anchors[z], s=27.5, c=PALETTE["anchor"], marker="D",
               edgecolors="white", linewidths=0.32, alpha=0.99, depthshade=False)
    ax.set_xlabel(xlabel, labelpad=3)
    ax.set_ylabel(ylabel, labelpad=3)
    ax.set_zlabel(zlabel, labelpad=3)
    ax.set_title(title, loc="left", pad=2, fontweight="bold", color=PALETTE["text"])


def save(fig, outdir: Path, stem: str):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(outdir / f"{stem}.{ext}", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", default=".")
    parser.add_argument("--output-dir", default="pca_figures")
    args = parser.parse_args()
    input_dir = Path(args.input_dir).resolve()
    outdir = Path(args.output_dir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    configure()
    candidate, selected, anchors, fills, rerun, coord, tors = load_data(input_dir)
    pc1, pc2, pc3 = [explained(x, coord, "PC") for x in ("PCA1", "PCA2", "PCA3")]
    tpc1, tpc2, tpc3 = [explained(x, tors, "TPC") for x in ("TPC1", "TPC2", "TPC3")]

    fig = plt.figure(figsize=(7.2, 3.08))
    gs = fig.add_gridspec(1, 2, wspace=0.28)
    a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1])
    plot_2d(a, candidate, anchors, fills, rerun, "PCA1", "PCA2", f"PCA1 ({pc1:.1f}%)", f"PCA2 ({pc2:.1f}%)", "A  Coordinate-PCA projection")
    plot_2d(b, candidate, anchors, fills, rerun, "TPC1", "TPC2", f"TPC1 ({tpc1:.1f}%)", f"TPC2 ({tpc2:.1f}%)", "B  Torsion-PCA projection")
    leg = b.legend(handles=handles(), loc="upper right", frameon=True, handletextpad=0.45,
                   borderpad=0.32, labelspacing=0.32, framealpha=0.97)
    leg.get_frame().set_linewidth(0.4); leg.get_frame().set_edgecolor(PALETTE["legend_edge"])
    fig.suptitle("ECD-blind 6+24 pair-aware PCA-Tor conformer selection", y=1.02, fontsize=9.0, fontweight="bold")
    fig.subplots_adjust(bottom=0.16, top=0.90, left=0.09, right=0.98)
    save(fig, outdir, "pca_2d_overview")

    fig = plt.figure(figsize=(7.2, 3.22))
    a = fig.add_subplot(1, 2, 1, projection="3d"); b = fig.add_subplot(1, 2, 2, projection="3d")
    plot_3d(a, candidate, anchors, fills, "PCA1", "PCA2", "PCA3", f"PCA1 ({pc1:.1f}%)", f"PCA2 ({pc2:.1f}%)", f"PCA3 ({pc3:.1f}%)", "A  Coordinate-PCA space")
    plot_3d(b, candidate, anchors, fills, "TPC1", "TPC2", "TPC3", f"TPC1 ({tpc1:.1f}%)", f"TPC2 ({tpc2:.1f}%)", f"TPC3 ({tpc3:.1f}%)", "B  Torsion-PCA space")
    fig.legend(handles=handles(), loc="lower center", ncol=3, bbox_to_anchor=(0.52, -0.03), frameon=False, handletextpad=0.4, columnspacing=1.05)
    fig.suptitle("Three-dimensional visualization of the final 6+24 PCA-Tor conformer set", y=1.02, fontsize=9.0, fontweight="bold")
    fig.subplots_adjust(bottom=0.16, top=0.92, left=0.02, right=0.98, wspace=0.08)
    save(fig, outdir, "pca_3d_overview")

    for stem, xyz, labels, title in [
        ("coordinate_pca_3d", ("PCA1", "PCA2", "PCA3"), (f"PCA1 ({pc1:.1f}%)", f"PCA2 ({pc2:.1f}%)", f"PCA3 ({pc3:.1f}%)"), "Coordinate-PCA conformational space"),
        ("torsion_pca_3d", ("TPC1", "TPC2", "TPC3"), (f"TPC1 ({tpc1:.1f}%)", f"TPC2 ({tpc2:.1f}%)", f"TPC3 ({tpc3:.1f}%)"), "Torsion-PCA conformational space"),
    ]:
        fig = plt.figure(figsize=(4.3, 3.8)); ax = fig.add_subplot(111, projection="3d")
        plot_3d(ax, candidate, anchors, fills, *xyz, *labels, title)
        leg = fig.legend(handles=handles(), loc="lower center", ncol=1, bbox_to_anchor=(0.54, 0.02), frameon=True)
        leg.get_frame().set_linewidth(0.4); leg.get_frame().set_edgecolor(PALETTE["legend_edge"])
        fig.subplots_adjust(bottom=0.24, top=0.95)
        save(fig, outdir, stem)

    fig = plt.figure(figsize=(7.2, 3.08)); gs = fig.add_gridspec(1, 2, wspace=0.28)
    a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1])
    plot_2d(a, candidate, anchors, fills, rerun, "PCA1", "PCA2", f"PCA1 ({pc1:.1f}%)", f"PCA2 ({pc2:.1f}%)", "A  Coordinate-PCA with rerun/rescue overlay", True)
    plot_2d(b, candidate, anchors, fills, rerun, "TPC1", "TPC2", f"TPC1 ({tpc1:.1f}%)", f"TPC2 ({tpc2:.1f}%)", "B  Torsion-PCA with rerun/rescue overlay", True)
    leg = b.legend(handles=handles(True), loc="upper right", frameon=True)
    leg.get_frame().set_linewidth(0.4); leg.get_frame().set_edgecolor(PALETTE["legend_edge"])
    fig.subplots_adjust(bottom=0.16, top=0.90, left=0.09, right=0.98)
    save(fig, outdir, "rerun_subset_overlay")

    (outdir / "figure_environment.txt").write_text(
        "Python 3.13.5\nDebian GNU/Linux 13 x86_64\nNumPy 2.3.5\npandas 2.2.3\nMatplotlib 3.10.8\nscikit-learn 1.8.0\nRDKit 2025.09.4\n",
        encoding="utf-8"
    )


if __name__ == "__main__":
    main()
