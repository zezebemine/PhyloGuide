"""Tie-aware AUROC/AP and confidence intervals sampled by whole spacer groups."""
import numpy as np


def detection_metrics(labels, scores):
    """Group tied scores; use trapezoidal AUROC and non-interpolated AP."""
    labels, scores = np.asarray(labels), np.asarray(scores)
    order = np.argsort(-scores, kind="stable")
    y, s = labels[order], scores[order]
    ends = np.r_[np.flatnonzero(np.diff(s)), len(s) - 1]
    tp = np.cumsum(y)[ends]
    fp = ends + 1 - tp
    recall = tp / y.sum()
    precision = tp / (tp + fp)
    tpr, fpr = np.r_[0, recall], np.r_[0, fp / (len(y) - y.sum())]
    return dict(auc=float(np.trapezoid(tpr, fpr)),
                ap=float(np.sum(np.diff(np.r_[0, recall]) * precision)),
                fpr=fpr, tpr=tpr, recall=np.r_[0, recall], precision=np.r_[1, precision])


def cluster_interval(groups, statistic, repeats=1000, seed=13):
    """Resample whole spacers, preserving sites and the paired method scores."""
    groups = np.asarray(groups)
    indices = [np.flatnonzero(groups == group) for group in sorted(set(groups))]
    rng = np.random.default_rng(seed)
    values = []
    for _ in range(repeats):
        draw = rng.integers(0, len(indices), len(indices))
        value = statistic(np.concatenate([indices[i] for i in draw]))
        if np.isfinite(value):
            values.append(value)
    return [float(v) for v in np.percentile(values, [2.5, 97.5])] if values else [None, None]
