"""Experiment 2: production CFD versus published GUIDE-seq read counts."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from Project13_scoring.cfd import DEFAULT_MANIFEST, load_cfd_tables
from .benchmark import pair_score, write_csv
from .metrics import cluster_interval


def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def correlation(x, y):
    # Fewer than three sites or constant values cannot support this comparison.
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return np.nan
    return float(spearmanr(x, y).statistic)


def evaluate_intensity(rows, repeats=1000, seed=13):
    off = [row for row in rows if not row["control"] and not row["on_target"]]
    metrics, per_guide = [], []
    for subset, sites in [("no_alternative_alignment", [r for r in off if not r["alternative_alignment"]]),
                          ("all_gap_free_representations", off)]:
        groups = sorted({r["guide_id"] for r in sites})
        for method, field, sign in [("CFD", "cfd", 1), ("Mismatch_count", "mismatches", -1)]:
            coefficients = []
            for guide in groups:
                selected = [r for r in sites if r["guide_id"] == guide]
                rho = correlation([sign * r[field] for r in selected], [r["reads"] for r in selected])
                per_guide.append(dict(subset=subset, guide_id=guide, method=method,
                                      n=len(selected), spearman=rho))
                if np.isfinite(rho):
                    coefficients.append(rho)
            values = np.array(coefficients)
            low, high = cluster_interval(np.arange(len(values)), lambda i: values[i].mean(), repeats, seed)
            metrics.append(dict(subset=subset, method=method, metric="macro_within_guide_spearman",
                                value=float(values.mean()), ci_low=low, ci_high=high,
                                n=len(sites), guides=len(groups), evaluable_guides=len(values)))
            pooled = correlation([sign * r[field] for r in sites], [r["off_on_read_ratio"] for r in sites])
            metrics.append(dict(subset=subset, method=method, metric="pooled_normalized_spearman",
                                value=pooled, ci_low="", ci_high="",
                                n=len(sites), guides=len(groups), evaluable_guides=""))
    return metrics, per_guide


def run_intensity(data, output, repeats=1000, seed=13):
    output.mkdir(parents=True, exist_ok=True)
    rows, tables = read_csv(data), load_cfd_tables()
    for row in rows:
        for key in ("source_row", "reads", "control", "on_target", "alternative_alignment"):
            row[key] = int(row[key])
    on_reads = {r["guide_id"]: r["reads"] for r in rows if r["on_target"]}
    for row in rows:
        row["cfd"], row["mismatches"] = pair_score(row["guide_seq"], row["target_seq"], tables)
        row["off_on_read_ratio"] = row["reads"] / on_reads[row["guide_id"]]
    metrics, guides = evaluate_intensity(rows, repeats, seed)
    write_csv(output / "sites.csv", rows)
    write_csv(output / "metrics.csv", metrics)
    write_csv(output / "by_guide.csv", guides)
    source = Path(__file__).resolve().parents[1]
    files = [source / "Project13_scoring/cfd.py", source / "Project13_searching/aligner.py"]
    files += [DEFAULT_MANIFEST.parent / item["path"] for item in tables.manifest["files"].values()]
    audit = dict(input_sha256=hashlib.sha256(data.read_bytes()).hexdigest(),
                 source_sha256={path.relative_to(source).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                                for path in files},
                 bootstrap_repeats=repeats, bootstrap_seed=seed,
                 resampling_unit="Evaluable guide coefficients for the macro mean",
                 primary_excludes="EMX1 control, intended sites and alternative gap alignments",
                 pooled_interpretation="Descriptive only; not a within-guide accuracy estimate")
    (output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(f"Experiment 2: recomputed {len(rows)} published pairs; saved {output}")
    return output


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
