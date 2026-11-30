"""Final composite: measured scaling curves, recall envelopes and seven sweeps."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from ..config import FIGURES_ROOT

# ----------------------------------------------------------------------------- style
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 6.5,
        "axes.linewidth": 0.5,
        "axes.labelsize": 6.5,
        "axes.titlesize": 6.5,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.minor.width": 0.35,
        "ytick.minor.width": 0.35,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.minor.size": 1.4,
        "ytick.minor.size": 1.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
)

METHODS = ["indexed", "exhaustive", "swoffinder", "blast"]
STY = {
    "indexed": dict(
        label="Our index",
        c="#D55E00",
        marker="o",
        mfc="#D55E00",
        ls="-",
        lw=1.5,
        ms=4.4,
        z=8,
    ),
    "exhaustive": dict(
        label="Exhaustive (reference)",
        c="#3A3A3A",
        marker="s",
        mfc="white",
        ls=(0, (2.4, 1.4)),
        lw=0.9,
        ms=3.7,
        z=5,
    ),
    "swoffinder": dict(
        label="SWOffinder",
        c="#0072B2",
        marker="^",
        mfc="#0072B2",
        ls="-",
        lw=0.9,
        ms=4.2,
        z=6,
    ),
    "blast": dict(
        label="BLAST",
        c="#009E73",
        marker="D",
        mfc="#009E73",
        ls="-",
        lw=0.9,
        ms=3.4,
        z=6,
    ),
}
GRID = "#E6E6E6"
BAND = "#EFEFEF"
MUTED = "#6E6E6E"

# (axis key, column title, levels, tick formatter, default level)
AXES = [
    ("span", "Gene span (kb)", [3000, 9000, 21000], lambda v: f"{v / 1000:g}", 9000),
    ("taxa", "Species", [8, 16, 32], lambda v: f"{v:g}", 8),
    (
        "background_genes",
        "Background genes\nper species",
        [2, 5, 10],
        lambda v: f"{v:g}",
        2,
    ),
    ("guides", "Guides per batch", [12, 24, 48], lambda v: f"{v:g}", 24),
    ("divergence", "Divergence\n(branch-length ×)", [0.5, 1, 2], lambda v: f"{v:g}", 1),
    (
        "conservation",
        "Protected CDS (%)",
        [0.25, 0.5, 0.75],
        lambda v: f"{v * 100:g}",
        0.5,
    ),
    ("edits", "Edit limit", [1, 2, 3], lambda v: f"{v:g}", 3),
]
WORKLOAD = ["span", "taxa", "background_genes"]


def plain(x, _pos=None):
    return f"{x:g}"


def log_axis(ax, which, ticks, lim):
    axis = ax.xaxis if which == "x" else ax.yaxis
    (ax.set_xscale if which == "x" else ax.set_yscale)("log")
    (ax.set_xlim if which == "x" else ax.set_ylim)(*lim)
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(plain))
    axis.set_minor_locator(NullLocator())


def hgrid(ax):
    ax.grid(axis="y", color=GRID, lw=0.3, zorder=0)
    ax.set_axisbelow(True)


def plot(results, image=None, data_root=None, panel_c_results=None):
    """Render measured medians; joined points are not regression fits."""
    results = Path(results)
    destination = Path(image) if image else FIGURES_ROOT / "benchmark.png"
    d = pd.read_csv(results)
    d["recall"] = d.site_recall * 100
    d["recall_min"] = d.site_recall_min * 100
    d["recall_max"] = d.site_recall_max * 100
    d["mbp"] = d.dna_bp / 1e6
    runtime_limits = (
        min(0.2, d.total_seconds_min.min() * 0.8),
        max(160, d.total_seconds_max.max() * 1.15),
    )
    memory_limits = (
        min(42, d.peak_tree_rss_sampled_mib_min.min() * 0.8),
        max(520, d.peak_tree_rss_sampled_mib_max.max() * 1.15),
    )

    def row(axis, level, method):
        r = d[(d.axis == axis) & np.isclose(d.value, level) & (d.method == method)]
        assert len(r) == 1, (axis, level, method, len(r))
        return r.iloc[0]

    # A real baseline input, shared by the original workload sweeps.
    default = {
        m: row("span", 9000, m)[
            ["total_seconds", "peak_tree_rss_sampled_mib", "recall"]
        ]
        for m in METHODS
    }
    # Panels B and C share a set of factor levels. Panel A keeps its original input.
    cond = pd.read_csv(panel_c_results) if panel_c_results is not None else d
    cond = cond.assign(recall=cond.site_recall * 100)
    settings = len(cond[["axis", "value"]].drop_duplicates())
    indexed = cond[cond.method == "indexed"]
    equal = indexed.indexed_equals_exhaustive.astype(str).str.lower().eq("true").sum()

    # workload sweep points for scaling panels
    work = d[d.axis.isin(WORKLOAD)].drop_duplicates(
        subset=["method", "dna_bp", "total_seconds"]
    )

    # ----------------------------------------------------------------------------- figure
    fig = plt.figure(figsize=(9.4 if panel_c_results is not None else 7.2, 8.1))
    outer = GridSpec(
        2,
        1,
        figure=fig,
        height_ratios=[0.43, 0.57],
        hspace=0.30,
        left=0.075,
        right=0.985,
        top=0.945,
        bottom=0.055 if panel_c_results is not None else 0.095,
    )
    top = GridSpecFromSubplotSpec(
        2,
        2,
        subplot_spec=outer[0],
        width_ratios=[1, 1.25],
        height_ratios=[1, 1],
        wspace=0.30,
        hspace=0.12,
    )
    ax_rt = fig.add_subplot(top[0, 0])
    ax_mem = fig.add_subplot(top[1, 0], sharex=ax_rt)
    ax_map = fig.add_subplot(top[:, 1])

    # ---- a: runtime / memory vs reference size -------------------------------------------
    for ax, col, cmin, cmax in [
        (ax_rt, "total_seconds", "total_seconds_min", "total_seconds_max"),
        (
            ax_mem,
            "peak_tree_rss_sampled_mib",
            "peak_tree_rss_sampled_mib_min",
            "peak_tree_rss_sampled_mib_max",
        ),
    ]:
        for m in METHODS:
            s = STY[m]
            w = work[work.method == m].sort_values("mbp")
            x, y = w.mbp.values, w[col].values
            # Connect measured medians in ascending reference-size order; no regression.
            ax.plot(
                x,
                y,
                color=s["c"],
                ls=s["ls"],
                lw=s["lw"] * 0.8,
                alpha=0.85,
                zorder=s["z"] - 1,
            )
            ax.vlines(x, w[cmin], w[cmax], color=s["c"], lw=0.6, zorder=s["z"])
            ax.plot(
                x,
                y,
                ls="none",
                marker=s["marker"],
                ms=s["ms"] * 0.85,
                mfc=s["mfc"],
                mec=s["c"],
                mew=0.7,
                zorder=s["z"] + 1,
            )
        hgrid(ax)

    log_axis(ax_rt, "y", [0.3, 1, 3, 10, 30, 100], runtime_limits)
    log_axis(ax_mem, "y", [50, 100, 200, 400], memory_limits)
    log_axis(
        ax_mem, "x", [0.1, 0.2, 0.5, 1], (work.mbp.min() * 0.85, work.mbp.max() * 1.16)
    )
    plt.setp(ax_rt.get_xticklabels(), visible=False)
    ax_rt.set_ylabel("Total runtime (s)")
    ax_mem.set_ylabel("Peak memory (MiB)")
    ax_mem.set_xlabel("Reference DNA searched (Mbp)")

    # speed-up bracket at the largest reference
    big = work.mbp.max()
    t_ex = work[(work.method == "exhaustive") & (work.mbp == big)].total_seconds.iloc[0]
    t_in = work[(work.method == "indexed") & (work.mbp == big)].total_seconds.iloc[0]
    xb = big * 1.09
    ax_rt.annotate(
        "",
        xy=(xb, t_in * 1.08),
        xytext=(xb, t_ex / 1.08),
        arrowprops=dict(
            arrowstyle="-|>", lw=0.6, color=STY["indexed"]["c"], mutation_scale=5
        ),
        annotation_clip=False,
    )
    ax_rt.text(
        xb * 0.94,
        np.sqrt(t_ex * t_in),
        f"{t_ex / t_in:.0f}×\nfaster",
        ha="right",
        va="center",
        fontsize=5.8,
        color=STY["indexed"]["c"],
        fontweight="bold",
    )
    if panel_c_results is None:
        ax_rt.text(
            0.02,
            0.97,
            "Gene span, species and background-gene\nsweeps pooled by reference size",
            transform=ax_rt.transAxes,
            fontsize=5.3,
            color=MUTED,
            va="top",
        )

    # ---- b: speed–completeness map ------------------------------------------------------
    for m in METHODS:
        s = STY[m]
        c = cond[cond.method == m]
        if m not in ("indexed", "exhaustive"):
            # Convex envelope in displayed (log-time, linear-recall) coordinates.
            xy = np.column_stack((c.total_seconds.to_numpy(), c.recall.to_numpy()))
            uv = np.column_stack((np.log10(xy[:, 0]), xy[:, 1]))
            order = sorted(range(len(uv)), key=lambda i: tuple(uv[i]))

            def cross(a, b, c):
                u, v = uv[b] - uv[a], uv[c] - uv[a]
                return u[0] * v[1] - u[1] * v[0]

            hull = []
            for seq in (order, order[::-1]):
                chain = []
                for idx in seq:
                    while len(chain) > 1 and cross(chain[-2], chain[-1], idx) <= 0:
                        chain.pop()
                    chain.append(idx)
                hull.extend(chain[:-1])
            ax_map.fill(
                xy[hull, 0],
                xy[hull, 1],
                color=s["c"],
                alpha=0.12,
                lw=0.5,
                ec=s["c"],
                zorder=1,
            )
        if m in ("indexed", "exhaustive") and c.recall.eq(100).all():
            ax_map.hlines(
                100,
                c.total_seconds.min(),
                c.total_seconds.max(),
                color=s["c"],
                lw=5,
                alpha=0.18,
                zorder=2,
                capstyle="round",
            )
        ax_map.plot(
            c.total_seconds,
            c.recall,
            ls="none",
            marker=s["marker"],
            ms=s["ms"] * 0.75,
            mfc=s["mfc"],
            mec=s["c"],
            mew=0.5,
            alpha=0.45,
            zorder=s["z"],
        )
        dv = default[m]
        ax_map.plot(
            dv.total_seconds,
            dv.recall,
            ls="none",
            marker=s["marker"],
            ms=s["ms"] * 1.9,
            mfc=s["mfc"],
            mec="white" if m != "exhaustive" else s["c"],
            mew=0.9,
            zorder=s["z"] + 2,
            clip_on=False,
        )

    map_min = min(0.2, cond.total_seconds.min() * 0.75)
    map_ticks = [0.1, 0.3, 1, 3, 10, 30, 100] if map_min < 0.1 else [0.3, 1, 3, 10, 30, 100]
    log_axis(ax_map, "x", map_ticks, (map_min, max(160, cond.total_seconds.max() * 1.2)))
    minimum_recall = max(0, min(40, 10 * int((cond.recall.min() - 3) // 10)))
    ax_map.set_ylim(minimum_recall, 106)
    ax_map.yaxis.set_major_locator(FixedLocator(list(range(minimum_recall, 101, 10))))
    ax_map.set_xlabel("Total runtime (s)")
    ax_map.set_ylabel("PAM-site recall (%)")
    hgrid(ax_map)

    ti, te = default["indexed"].total_seconds, default["exhaustive"].total_seconds
    ax_map.annotate(
        "",
        xy=(ti * 1.35, 103.2),
        xytext=(te / 1.35, 103.2),
        arrowprops=dict(
            arrowstyle="-|>", lw=0.7, color=STY["indexed"]["c"], mutation_scale=6
        ),
    )
    ax_map.text(
        np.sqrt(ti * te),
        104.2,
        f"{te / ti:.0f}× faster at baseline · identical site sets at {equal}/{settings} levels",
        ha="center",
        va="bottom",
        fontsize=5.8,
        color=STY["indexed"]["c"],
        fontweight="bold",
    )

    def range_label(m, x, y, ha="left"):
        c = cond[cond.method == m]
        ax_map.text(
            x,
            y,
            f"{STY[m]['label']}\nrecall {c.recall.min():.0f}–{c.recall.max():.0f}%\n"
            f"{c.total_seconds.min():.2g}–{c.total_seconds.max():.2g} s",
            fontsize=5.8,
            color=STY[m]["c"],
            ha=ha,
            va="center",
        )

    range_label("swoffinder", 4.0, 85)
    range_label("blast", 4.0, 54)
    ci = cond[cond.method == "indexed"]
    ax_map.text(
        ci.total_seconds.min(),
        96.2,
        f"Our index  {ci.total_seconds.min():.2g}–{ci.total_seconds.max():.2g} s",
        fontsize=5.8,
        color=STY["indexed"]["c"],
        ha="left",
        va="top",
    )
    ce = cond[cond.method == "exhaustive"]
    ax_map.text(
        ce.total_seconds.max(),
        96.2,
        f"Exhaustive  {ce.total_seconds.min():.2g}–{ce.total_seconds.max():.3g} s",
        fontsize=5.8,
        color=STY["exhaustive"]["c"],
        ha="right",
        va="top",
    )
    if panel_c_results is None:
        ax_map.text(
            0.985,
            0.02,
            f"{settings} factor levels include shared baselines. Large points highlight the 9-kb baseline.",
            transform=ax_map.transAxes,
            ha="right",
            va="bottom",
            fontsize=5.3,
            color=MUTED,
        )

    # ---- c: full parameter matrix -------------------------------------------------------
    if panel_c_results is not None:
        from .guidance import FACTORS, METRICS, draw_matrix

        grid = GridSpecFromSubplotSpec(
            len(METRICS), len(FACTORS), subplot_spec=outer[1], wspace=0.18, hspace=0.22,
        )
        axes = np.array([[fig.add_subplot(grid[row, column]) for column in range(len(FACTORS))]
                         for row in range(len(METRICS))])
        draw_matrix(cond, axes, title_size=6.8)
        matrix_anchor = axes[0, 0]
    else:
        METRICS = [
            (
                "total_seconds",
                "Total runtime (s)",
                "log",
                [0.3, 1, 3, 10, 30, 100],
                runtime_limits,
            ),
            (
                "peak_tree_rss_sampled_mib",
                "Peak memory (MiB)",
                "log",
                [50, 100, 200, 400],
                memory_limits,
            ),
            ("recall", "PAM-site recall (%)", "lin", [40, 60, 80, 100], (30, 104)),
        ]
        mat = GridSpecFromSubplotSpec(
            3,
            8,
            subplot_spec=outer[1],
            width_ratios=[1, 1, 1, 1, 0.22, 1, 1, 1],
            height_ratios=[1, 0.82, 1],
            wspace=0.12,
            hspace=0.16,
        )
        OFF = dict(zip(METHODS, [-0.2, -0.067, 0.067, 0.2]))
        colpos = [0, 1, 2, 3, 5, 6, 7]
        mat_axes = {}
        for ri, (col, ylabel, scale, ticks, lim) in enumerate(METRICS):
            cmin, cmax = (col + "_min", col + "_max")
            for ci_, (axis, title, levels, fmt, dflt) in enumerate(AXES):
                ax = fig.add_subplot(mat[ri, colpos[ci_]], sharey=mat_axes.get((ri, 0)))
                mat_axes[(ri, ci_)] = ax
                di = levels.index(dflt)
                if axis != "conservation":
                    ax.axvspan(di - 0.4, di + 0.4, color=BAND, zorder=0, lw=0)
                if col == "recall":
                    ax.axhline(100, color="black", lw=0.6, zorder=3)
                for m in METHODS:
                    if col == "recall" and m == "exhaustive":
                        continue
                    s = STY[m]
                    rs = [row(axis, lv, m) for lv in levels]
                    x = np.arange(3) + OFF[m]
                    y = np.array([r[col] for r in rs])
                    ax.vlines(
                        x,
                        [r[cmin] for r in rs],
                        [r[cmax] for r in rs],
                        color=s["c"],
                        lw=0.6,
                        zorder=s["z"],
                    )
                    ax.plot(
                        x,
                        y,
                        color=s["c"],
                        ls=s["ls"],
                        lw=s["lw"] * 0.85,
                        marker=s["marker"],
                        ms=s["ms"] * 0.85,
                        mfc=s["mfc"],
                        mec=s["c"],
                        mew=0.7,
                        zorder=s["z"],
                        clip_on=False,
                    )
                ax.set_xlim(-0.5, 2.5)
                ax.set_xticks(range(3))
                if ri == 2:
                    ax.set_xticklabels([fmt(v) for v in levels])
                else:
                    ax.tick_params(axis="x", labelbottom=False)
                if scale == "log":
                    log_axis(ax, "y", ticks, lim)
                else:
                    ax.set_ylim(*lim)
                    ax.yaxis.set_major_locator(FixedLocator(ticks))
                hgrid(ax)
                if ci_ == 0:
                    ax.set_ylabel(ylabel)
                else:
                    ax.tick_params(
                        axis="y", labelleft=(ci_ == 4), length=2.0 if ci_ == 4 else 0
                    )
                    if ci_ != 4:
                        ax.spines["left"].set_visible(False)
                if ri == 0:
                    ax.set_title(title, fontsize=6.2, pad=3, linespacing=1.0, va="bottom")

        # annotations in recall row
        ax0 = mat_axes[(2, 0)]
        ax0.plot([-0.4, -0.15], [76, 76], color="black", lw=0.6)
        ax0.text(
            -0.1,
            78,
            "Exhaustive = 100%\n(reference)",
            fontsize=5.2,
            va="center",
            color="black",
        )
        ax0.text(
            -0.4,
            64,
            "Our index lies on it\nin all 21 conditions",
            fontsize=5.2,
            va="center",
            color=STY["indexed"]["c"],
        )

        # group headers above the matrix
        def group_header(c0, c1, text):
            a0, a1 = mat_axes[(0, c0)].get_position(), mat_axes[(0, c1)].get_position()
            y = a0.y1 + 0.038
            fig.add_artist(
                Line2D(
                    [a0.x0, a1.x1],
                    [y, y],
                    color="#444444",
                    lw=0.6,
                    transform=fig.transFigure,
                )
            )
            fig.text(
                (a0.x0 + a1.x1) / 2,
                y + 0.004,
                text,
                ha="center",
                va="bottom",
                fontsize=6.5,
                fontweight="bold",
            )

        group_header(0, 3, "Workload size")
        group_header(4, 6, "Sequence divergence and search stringency")

        matrix_anchor = mat_axes[(0, 0)]

    # ---- legend and panel letters --------------------------------------------------------
    handles = [
        Line2D(
            [],
            [],
            color=STY[m]["c"],
            ls=STY[m]["ls"],
            lw=STY[m]["lw"],
            marker=STY[m]["marker"],
            ms=STY[m]["ms"],
            mfc=STY[m]["mfc"],
            mec=STY[m]["c"],
            label=STY[m]["label"],
        )
        for m in METHODS
    ]
    if panel_c_results is None:
        handles.append(plt.Rectangle((0, 0), 1, 1, fc=BAND, ec="none", label="Baseline level"))
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), frameon=False,
               bbox_to_anchor=(0.5, 0.995), handlelength=2.2, handletextpad=0.5,
               columnspacing=1.5, fontsize=6.5)

    def letter(ax, s, dx=-0.055, dy=0.012):
        p = ax.get_position()
        fig.text(p.x0 + dx, p.y1 + dy, s, fontsize=8, fontweight="bold", va="bottom")

    letter(ax_rt, "a")
    letter(ax_map, "b", dx=-0.06)
    letter(matrix_anchor, "c", dy=0.045)

    if panel_c_results is None:
        fig.text(
            0.075,
            0.061,
            "Points: medians over 3 data seeds; vertical lines: seed min–max, not confidence intervals.",
            fontsize=5.5,
            color=MUTED,
        )
        fig.text(
            0.075,
            0.047,
            "a: medians joined by DNA size across three sweeps (not one-factor trajectories). b: envelopes show condition spread.",
            fontsize=5.5,
            color=MUTED,
        )
        fig.text(
            0.075,
            0.033,
            "Grey bands: baseline levels; protected-CDS sweep uses an independent layout (no shared baseline).",
            fontsize=5.5,
            color=MUTED,
        )
        fig.text(
            0.075,
            0.019,
            "Baseline: 8 species × 3 genes, 9-kb target span, 24 guides. Exact NGG; bulge ≤1 nt; edits ≤3 unless varied.",
            fontsize=5.5,
            color=MUTED,
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(destination, dpi=600)
    plt.close(fig)
    return destination
