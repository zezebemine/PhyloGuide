"""Plot the detection experiment directly from a saved site CSV."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .benchmark import read_sites, subsets
from ..metrics import detection_metrics


def plot_detection(results, image):
    rows = read_sites(results)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titleweight": "bold", "svg.fonttype": "none"})
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.6))
    fig.suptitle("CFD off-target detection in the CRISPOR candidate set", y=.965, fontsize=17)
    titles = ("All reported PAMs", "NGG only", "NGG and ≤3 mismatches")
    for column, (title, data) in enumerate(zip(titles, subsets(rows).values())):
        labels = np.array([r["detected"] for r in data])
        for name, scores, color in [
            ("CFD", [r["cfd"] for r in data], "#147D92"),
            ("Mismatch count", [-r["mismatches"] for r in data], "#CA7339"),
        ]:
            values = detection_metrics(labels, scores)
            axes[0, column].plot(values["fpr"], values["tpr"], color=color, lw=2,
                                 label=f"{name}: AUC {values['auc']:.3f}")
            axes[1, column].step(values["recall"], values["precision"], where="pre",
                                 color=color, lw=2, label=f"{name}: AP {values['ap']:.3f}")
        axes[0, column].plot([0, 1], [0, 1], "--", color="#B8C0C8", lw=1)
        axes[1, column].axhline(labels.mean(), ls="--", color="#8995A1", lw=1,
                                label=f"Positive fraction: {labels.mean():.2%}")
        axes[0, column].set_title(f"{title}\n{len(data):,} pairs, {labels.sum()} detected", fontsize=12, pad=12)
        axes[0, column].set(xlabel="False-positive rate", ylabel="True-positive rate")
        axes[1, column].set(xlabel="Recall", ylabel="Precision")
        for row, ax in enumerate(axes[:, column]):
            ax.set(xlim=(0, 1), ylim=(0, 1.02))
            ax.legend(loc="lower right" if row == 0 else "upper right", frameon=False, fontsize=9)
            ax.grid(alpha=.12)
    fig.text(.07, .037,
        "27 assay templates / 26 spacer sequences. Baseline = negative mismatch count, with ties kept.\n"
        "Retrospective detection labels assess site-level CFD. They do not validate CTSI/F or absolute cleavage probability.",
        fontsize=9, color="#4C5966", va="bottom")
    fig.subplots_adjust(bottom=.16, top=.85, left=.07, right=.97, wspace=.30, hspace=.52)
    image = Path(image)
    image.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image, dpi=220, facecolor="white")
    plt.close(fig)
    return image
