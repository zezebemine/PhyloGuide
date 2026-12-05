"""Plot experiment 2 from saved GUIDE-seq result tables."""
from pathlib import Path

import numpy as np

from ..common import read_csv


def plot_intensity(results, image):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [r for r in read_csv(results / "sites.csv")
            if r["control"] == r["on_target"] == r["alternative_alignment"] == "0"]
    guides = [r for r in read_csv(results / "by_guide.csv")
              if r["subset"] == "no_alternative_alignment" and np.isfinite(float(r["spearman"]))]
    metrics = {(r["method"], r["metric"]): float(r["value"])
               for r in read_csv(results / "metrics.csv") if r["subset"] == "no_alternative_alignment"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 6.4))
    fig.suptitle("Experiment 2 | CFD versus observed off-target signal", y=.96, fontsize=16)
    axes[0].scatter([float(r["cfd"]) for r in rows], [float(r["off_on_read_ratio"]) for r in rows],
                    s=46, color="#147D92", alpha=.78, edgecolor="white", linewidth=.6)
    axes[0].set(xscale="log", yscale="log", xlabel="CFD (log scale)",
                ylabel="Off-target / on-target GUIDE-seq reads", title=f"Detected off-targets only (n = {len(rows)})")
    axes[0].text(.04, .94, f"Pooled Spearman ρ = {metrics['CFD', 'pooled_normalized_spearman']:.3f}\n"
                          "Descriptive; sites remain clustered by guide",
                 transform=axes[0].transAxes, va="top", fontsize=10)
    names = sorted({r["guide_id"] for r in guides})
    for method, offset, color, label in [("CFD", -.12, "#147D92", "CFD"),
                                         ("Mismatch_count", .12, "#CA7339", "Mismatch count")]:
        selected = {r["guide_id"]: r for r in guides if r["method"] == method}
        axes[1].scatter([float(selected[g]["spearman"]) for g in names], np.arange(len(names)) + offset,
                        color=color, s=70, label=label, zorder=3)
    counts = {r["guide_id"]: r["n"] for r in guides}
    axes[1].set_yticks(np.arange(len(names)), [f"{g}  (n={counts[g]})" for g in names])
    axes[1].set(xlim=(-1.1, 1.1), xlabel="Within-guide Spearman correlation",
                title="Same-guide comparisons (at least 3 sites)")
    axes[1].invert_yaxis()
    axes[1].axvline(0, ls="--", color="#A0AAB3", lw=1)
    axes[1].legend(frameon=False, loc="upper right")
    for ax in axes:
        ax.grid(alpha=.15)
    fig.text(.065, .025,
             f"Macro within-guide ρ: CFD {metrics['CFD', 'macro_within_guide_spearman']:.3f}; "
             f"mismatch count {metrics['Mismatch_count', 'macro_within_guide_spearman']:.3f}. "
             f"Only {len(names)} guides support this comparison.\n"
             "EMX1 control, intended sites and 10 alternative gap alignments excluded. Positive-only data; no AUROC.",
             fontsize=9, color="#4C5966", va="bottom")
    fig.subplots_adjust(bottom=.18, top=.85, left=.07, right=.97, wspace=.37)
    image = Path(image)
    image.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image, dpi=220, facecolor="white")
    plt.close(fig)
    return image
