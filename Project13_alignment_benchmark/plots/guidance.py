"""Draw panel C against the assignment's experimental factors and metrics."""

from argparse import ArgumentParser
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np
import pandas as pd

from ..config import FIGURES_ROOT, RESULTS_ROOT
from .simulation import METHODS, STY, hgrid, log_axis


FACTORS = (
    ("span", "Target gene\nspan (kb)", (3000, 9000, 21000)),
    ("taxa", "Species", (8, 16, 32)),
    ("background_genes", "Database size\n(background genes/species)", (2, 5, 10)),
    ("pam_density", "PAM sites\nper kb", (1, 2, 3)),
    ("divergence", "Phylogenetic\ndivergence (×)", (0.5, 1, 2)),
    ("conservation", "Protected\nCDS (%)", (0.25, 0.5, 0.75)),
    ("mismatches", "Allowed\nmismatches", (1, 2, 3)),
    ("off_target_hits", "Non-target\nsite hits", (1, 2, 3)),
)
METRICS = (
    ("total_seconds", "Total runtime (s)"),
    ("peak_tree_rss_sampled_mib", "Peak memory (MiB)"),
    ("site_recall", "PAM-site recall (%)"),
)
NOTES = (
    "Points show three-seed medians. Whiskers show seed min–max. Recall uses exhaustive search as the reference.",
    "PAM density is measured after varying background GC. Non-target hits vary across equal-size query batches on the same DNA.",
    "PAM density, mismatch and non-target sweeps use a 3-kb target-gene span. The mismatch sweep disables gaps.",
)


def tick_labels(axis, levels, data):
    if axis == "pam_density":
        return [f"{data[data.value == level].pam_sites_per_kb.median():.0f}" for level in levels]
    if axis == "off_target_hits":
        return [f"{data[data.value == level].reference_off_target_hits.median():.0f}" for level in levels]
    multiplier = {"span": 0.001, "conservation": 100}.get(axis, 1)
    return [f"{level * multiplier:g}" for level in levels]


def draw_matrix(data, axes, title_size=8):
    offsets = dict(zip(METHODS, (-0.16, -0.05, 0.05, 0.16)))
    tmin, tmax = data.total_seconds_min.min(), data.total_seconds_max.max()
    mmin, mmax = data.peak_tree_rss_sampled_mib_min.min(), data.peak_tree_rss_sampled_mib_max.max()

    for column, (factor, title, levels) in enumerate(FACTORS):
        group = data[data.axis == factor]
        labels = tick_labels(factor, levels, group)
        for row, (metric, label) in enumerate(METRICS):
            ax = axes[row, column]
            for method in METHODS:
                style = STY[method]
                result = group[group.method == method].set_index("value")
                central, low, high = result.loc[list(levels), [metric, metric + "_min", metric + "_max"]].to_numpy().T
                if metric == "site_recall":
                    central, low, high = central * 100, low * 100, high * 100
                x = np.arange(len(levels)) + offsets[method]
                ax.vlines(x, low, high, color=style["c"], lw=0.6, zorder=style["z"])
                ax.plot(x, central, color=style["c"], ls=style["ls"], marker=style["marker"],
                        mfc=style["mfc"], ms=3.6, lw=style["lw"], zorder=style["z"])
            ax.set_xlim(-0.42, len(levels) - 0.58)
            ax.set_xticks(range(len(levels)), labels)
            ax.tick_params(axis="x", labelbottom=row == len(METRICS) - 1)
            if row == 0:
                ax.set_title(title, fontsize=title_size, fontweight="bold", pad=6)
                log_axis(ax, "y", [0.1, 0.3, 1, 3, 10, 30, 100], (min(0.08, 0.8*tmin), max(130, 1.2*tmax)))
            elif row == 1:
                log_axis(ax, "y", [25, 50, 100, 200, 400], (min(20, 0.8*mmin), max(520, 1.2*mmax)))
            else:
                ax.set_ylim(-5, 105)
                ax.yaxis.set_major_locator(FixedLocator((0, 50, 100)))
                ax.yaxis.set_minor_locator(NullLocator())
            hgrid(ax)
            if column == 0:
                ax.set_ylabel(label, fontsize=8)
            else:
                ax.tick_params(axis="y", labelleft=False, left=False)
                ax.spines["left"].set_visible(False)


def draw(results, image):
    data = pd.read_csv(results / "panel_c.csv")
    fig, axes = plt.subplots(len(METRICS), len(FACTORS), figsize=(11.3, 6.0))
    draw_matrix(data, axes)
    fig.subplots_adjust(left=0.088, right=0.987, top=0.769, bottom=0.17, wspace=0.16, hspace=0.33)
    fig.text(0.088, 0.947, "C   Alignment performance by experimental factor", fontsize=17, weight="bold")
    handles = [Line2D([], [], color=STY[method]["c"], marker=STY[method]["marker"],
                      mfc=STY[method]["mfc"], label=STY[method]["label"]) for method in METHODS]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.08, 0.916), frameon=False, ncol=4, fontsize=8)
    for y, note in zip((0.104, 0.073, 0.042), NOTES):
        fig.text(0.088, y, note, fontsize=7.6, color="#4a5862")
    image.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image, dpi=320, facecolor="white")
    plt.close(fig)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS_ROOT / "guidance_aligned")
    parser.add_argument("--image", type=Path, default=FIGURES_ROOT / "benchmark_C_guidance.png")
    args = parser.parse_args()
    draw(args.results, args.image)


if __name__ == "__main__":
    main()
