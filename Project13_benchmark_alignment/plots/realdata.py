"""Plot the source tree, loci and repeated measurements for the real case."""

import csv
import json
from pathlib import Path

from Project13_generating.tree import parse_newick
from ..realdata import WANTED, GENES
from ..config import METHODS
from ..config import FIGURES_ROOT, REAL_DATA

LABELS = {
    "exhaustive": "Exhaustive",
    "indexed": "Our index",
    "swoffinder": "SWOffinder",
    "blast": "BLAST",
}
COLORS = {
    "exhaustive": "#3A3A3A",
    "indexed": "#D55E00",
    "swoffinder": "#0072B2",
    "blast": "#009E73",
}
COMMON = {
    "pan_troglodytes": "Chimpanzee",
    "pan_paniscus": "Bonobo",
    "homo_sapiens": "Human",
    "gorilla_gorilla": "Western gorilla",
    "pongo_abelii": "Sumatran orangutan",
    "nomascus_leucogenys": "Northern white-cheeked gibbon",
}
PANEL_TITLE_SIZE = 11


def tree_and_loci(fig, spec, loci, newick):
    from matplotlib.offsetbox import AnnotationBbox
    from matplotlib.patches import Rectangle
    from .species_icons import portrait

    tree = parse_newick(newick)
    ordered = []

    def visit(node):
        if node.is_leaf:
            ordered.append(node.name)
        else:
            for child in node.children:
                visit(child)

    visit(tree)
    y = {s: len(ordered) - 1 - i for i, s in enumerate(ordered)}
    heights = {}

    def height(node):
        h = 0 if node.is_leaf else 1 + max(height(c) for c in node.children)
        heights[id(node)] = h
        return h

    deepest = height(tree)
    positions = {}

    def position(node):
        x = deepest - heights[id(node)]
        cy = (
            y[node.name]
            if node.is_leaf
            else sum(position(c)[1] for c in node.children) / len(node.children)
        )
        positions[id(node)] = (x, cy)
        return x, cy

    position(tree)
    grid = spec.subgridspec(1, 2, width_ratios=[0.48, 0.52], wspace=0.05)
    ax = fig.add_subplot(grid[0])
    matrix = fig.add_subplot(grid[1], sharey=ax)

    def draw(node):
        x, cy = positions[id(node)]
        if node.children:
            ys = [positions[id(c)][1] for c in node.children]
            target_split = all(child.is_leaf and child.name in WANTED for child in node.children)
            ax.plot(
                [x, x], [min(ys), max(ys)],
                color=COLORS["indexed"] if target_split else "#4B5563",
                lw=2 if target_split else 1.6,
            )
            for child in node.children:
                xx, yy = positions[id(child)]
                color = (
                    COLORS["indexed"]
                    if child.is_leaf and child.name in WANTED
                    else "#4B5563"
                )
                ax.plot(
                    [x, xx],
                    [yy, yy],
                    color=color,
                    lw=2 if color == COLORS["indexed"] else 1.5,
                )
                draw(child)
        else:
            target = node.name in WANTED
            color = COLORS["indexed"] if target else "#303946"
            ax.plot(x, cy, "o", ms=5, color=color)
            icon_x = deepest + 0.52
            label_x = deepest + 0.96
            ax.add_artist(AnnotationBbox(portrait(node.name), (icon_x, cy), frameon=False, pad=0))
            ax.text(
                label_x,
                cy + 0.145,
                node.name.replace("_", " ").capitalize(),
                fontstyle="italic",
                fontsize=9,
                color=color,
                va="center",
            )
            suffix = " | HBB guide source" if target else ""
            ax.text(
                label_x,
                cy - 0.145,
                COMMON[node.name] + suffix,
                fontsize=8,
                color=color,
                va="center",
            )

    draw(tree)
    ax.set_xlim(-0.2, deepest + 6.2)
    ax.set_ylim(-0.65, len(ordered) - 0.25)
    ax.axis("off")
    ax.set_title(
        "A",
        loc="left",
        fontsize=PANEL_TITLE_SIZE,
        weight="bold",
        pad=17,
    )
    matrix.set_title(
        "B",
        loc="left",
        fontsize=PANEL_TITLE_SIZE,
        weight="bold",
        pad=17,
    )
    by_key = {(r["species"], r["orthogroup"]): r for r in loci}
    for col, gene in enumerate(GENES):
        matrix.text(
            col + 0.5,
            len(ordered) - 0.20,
            gene,
            ha="center",
            fontsize=9,
            weight="bold",
            color=COLORS["indexed"] if gene == "HBB" else "#303946",
        )
        for species in ordered:
            locus = by_key[species, gene]
            cy = y[species]
            target = species in WANTED and gene == "HBB"
            matrix.add_patch(
                Rectangle(
                    (col + 0.015, cy - 0.475),
                    0.97,
                    0.95,
                    facecolor="#F9DBC2" if target else "#F2F4F7",
                    edgecolor="white",
                )
            )
            actual = locus["display_name"]
            matrix.text(
                col + 0.5,
                cy + 0.26,
                f"{actual} | {locus['span_bp']/1000:.1f} kb",
                ha="center",
                va="center",
                fontsize=8.7,
                weight="bold" if target else "normal",
            )
            matrix.text(
                col + 0.5,
                cy,
                locus["gene_id"],
                ha="center",
                va="center",
                fontsize=7.2,
                color="#3F4852",
            )
            frag = (
                f"; {locus['reference_fragments']} segments"
                if locus["reference_fragments"] > 1
                else ""
            )
            matrix.text(
                col + 0.5,
                cy - 0.26,
                f"{locus['exon_count']} canonical exons{frag}",
                ha="center",
                va="center",
                fontsize=7.2,
                color="#5C6570",
            )
    matrix.set_xlim(0, 3)
    matrix.axis("off")


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def method_panel(ax, runs, summary, metric, ylabel, letter):
    """Show every repeat and the median, without connecting different methods."""
    import numpy as np
    from matplotlib.ticker import PercentFormatter

    markers = {"exhaustive": "s", "indexed": "o", "swoffinder": "^", "blast": "D"}
    methods = ("indexed", "exhaustive", "swoffinder", "blast")
    for x, method in enumerate(methods):
        observations = [float(row[metric]) for row in runs if row["method"] == method]
        median = float(summary[method][metric])
        scale = 100 if metric == "site_recall" else 1
        values = np.array(observations) * scale
        median *= scale
        ax.vlines(x, values.min(), values.max(), color=COLORS[method], lw=1)
        ax.scatter(
            x + np.linspace(-0.13, 0.13, len(values)),
            values,
            s=22,
            color=COLORS[method],
            alpha=0.55,
            marker=markers[method],
            zorder=3,
        )
        ax.plot(
            [x - 0.19, x + 0.19],
            [median, median],
            color=COLORS[method],
            lw=2.2,
            zorder=4,
        )
        label = f"{median:.2f} s" if metric == "total_seconds" else f"{median:.0f} MiB"
        if metric == "site_recall":
            label = f"{median:.1f}%\n{int(float(summary[method]['fn_sites']))} missed"
        ax.annotate(
            label,
            (x, values.max()),
            xytext=(0, 9),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9,
            color=COLORS[method],
        )
    ax.set_xticks(
        range(4), ["Our index", "Exhaustive", "SWOffinder", "BLAST"], fontsize=9
    )
    ax.set_xlim(-0.5, 3.5)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.set_title(letter, loc="left", weight="bold", fontsize=PANEL_TITLE_SIZE, pad=12)
    ax.tick_params(length=3, labelsize=9)
    ax.grid(axis="y", color="#E7EBEF", lw=0.6)
    ax.set_axisbelow(True)
    if metric == "total_seconds":
        ax.set_yscale("log")
        low = min(float(row[metric]) for row in runs)
        high = max(float(row[metric]) for row in runs)
        ax.set_ylim(low * 0.6, high * 2)
    elif metric == "site_recall":
        ax.set_ylim(0, 128)
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.yaxis.set_major_formatter(PercentFormatter(100))
    else:
        ax.set_ylim(0, max(float(row[metric]) for row in runs) * 1.3)


def plot(results, image=None, data_root=REAL_DATA):
    """Render the fixed largest real case from its existing per-run measurements."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    root = Path(results)
    destination = Path(image) if image else FIGURES_ROOT / "real_data_benchmark.png"
    runs = read_rows(root)
    if len({row["case"] for row in runs}) != 1:
        raise ValueError(
            "Real-data plot expects one complete case, not the historical parameter sweeps"
        )
    from ..realdata import plot_tables

    summary, _ = plot_tables(runs)
    loci = json.loads(runs[0]["loci_json"])
    repeats = {
        method: sum(row["method"] == method for row in runs) for method in METHODS
    }
    if len(set(repeats.values())) != 1:
        raise ValueError(
            "All four methods must have the same number of repeats in the real case study"
        )
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 250,
        }
    )
    fig = plt.figure(figsize=(14, 7.2), dpi=plt.rcParams["savefig.dpi"])
    grid = fig.add_gridspec(
        2,
        3,
        height_ratios=[1.35, 1],
        left=0.065,
        right=0.98,
        bottom=0.105,
        top=0.925,
        hspace=0.46,
        wspace=0.32,
    )
    tree_and_loci(fig, grid[0, :], loci, runs[0]["species_tree_newick"])
    for column, (metric, ylabel, letter) in enumerate(
        [
            ("total_seconds", "Total batch time (s, log scale)", "C"),
            (
                "peak_tree_rss_sampled_mib",
                "Sampled peak RSS (MiB)",
                "D",
            ),
            ("site_recall", "PAM-site recall", "E"),
        ]
    ):
        method_panel(
            fig.add_subplot(grid[1, column]),
            runs,
            summary,
            metric,
            ylabel,
            letter,
        )
    handles = [
        Line2D(
            [],
            [],
            color=COLORS[method],
            marker=marker,
            ls="none",
            ms=6,
            label=LABELS[method],
        )
        for method, marker in zip(
            ("indexed", "exhaustive", "swoffinder", "blast"), ("o", "s", "^", "D")
        )
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        ncol=4,
        frameon=False,
        fontsize=10,
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(destination, facecolor="white")
    plt.close(fig)
    return destination
