"""Score published guide-target pairs with production CFD, then evaluate detection."""
import csv
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from Project13_scoring.cfd import DEFAULT_MANIFEST, calculate_site_cfd, load_cfd_tables
from Project13_searching.aligner import align_with_gaps
from . import PACKAGE_ROOT
from .metrics import cluster_interval, detection_metrics


def read_sites(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        for key in ("detected", "mismatches"):
            row[key] = int(row[key])
        for key in ("cfd", "published_cfd"):
            row[key] = float(row[key])
    return rows


def read_inputs(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        row["detected"] = int(row["detected"])
        row["published_cfd"] = float(row["published_cfd"])
    return rows


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pair_score(guide, target, tables):
    """Compare known 20+3 nt pairs without running a genome search or allowing gaps."""
    alignment = next(align_with_gaps(guide, target[:20], max_edit_distance=20,
                                   max_total_bulge_nt=0))
    hit = SimpleNamespace(pam=target[-3:], bulge_count=0,
                          mismatch_details=alignment["mismatch_details"])
    return calculate_site_cfd(hit, tables).cfd, alignment["mismatch_count"]


def subsets(rows):
    return {
        "all_reported": rows,
        "NGG_only": [r for r in rows if r["target_seq"][-2:] == "GG"],
        "NGG_mm_le3": [r for r in rows if r["target_seq"][-2:] == "GG" and r["mismatches"] <= 3],
    }


def evaluate_detection(rows, repeats=1000, seed=13):
    metrics = []
    for subset, data in subsets(rows).items():
        labels = np.array([r["detected"] for r in data])
        groups = np.array([r["guide_id"][:20] for r in data])
        predictions = {"CFD": np.array([r["cfd"] for r in data]),
                       "Mismatch_count": -np.array([r["mismatches"] for r in data])}
        for method in (*predictions, "CFD_minus_Mismatch_count"):
            for metric in ("auc", "ap"):
                def statistic(idx):
                    y = labels[idx]
                    # AUROC is undefined if a bootstrap draw has only one class.
                    if y.sum() == 0 or y.sum() == len(y):
                        return np.nan
                    if method != "CFD_minus_Mismatch_count":
                        return detection_metrics(y, predictions[method][idx])[metric]
                    return (detection_metrics(y, predictions["CFD"][idx])[metric]
                            - detection_metrics(y, predictions["Mismatch_count"][idx])[metric])
                low, high = cluster_interval(groups, statistic, repeats, seed)
                metrics.append(dict(subset=subset, method=method, metric=metric,
                    value=statistic(np.arange(len(data))), ci_low=low, ci_high=high,
                    n=len(data), positives=int(labels.sum()), clusters=len(set(groups))))
        print(f"Evaluated {subset}: {len(data):,} pairs, {labels.sum()} detected", flush=True)
    return metrics


def run_benchmark(data, output, repeats=1000, seed=13):
    output.mkdir(parents=True, exist_ok=True)
    rows, tables = read_inputs(data), load_cfd_tables()
    for row in rows:
        row["cfd"], row["mismatches"] = pair_score(row["guide_id"][:20], row["target_seq"], tables)
    write_csv(output / "detection.csv", rows)
    print(f"Recomputed production CFD for {len(rows):,} published pairs", flush=True)
    write_csv(output / "metrics.csv", evaluate_detection(rows, repeats, seed))
    source_files = ["Project13_scoring/cfd.py", "Project13_searching/aligner.py"]
    source_files += [(DEFAULT_MANIFEST.parent / item["path"]).relative_to(PACKAGE_ROOT.parent).as_posix()
                     for item in tables.manifest["files"].values()]
    audit = dict(input_sha256=hashlib.sha256(data.read_bytes()).hexdigest(),
        source_sha256={name: hashlib.sha256((PACKAGE_ROOT.parent / name).read_bytes()).hexdigest()
                       for name in source_files},
        rows=len(rows), detected=sum(r["detected"] for r in rows),
        assay_templates=len({r["guide_id"] for r in rows}),
        unique_spacers=len({r["guide_id"][:20] for r in rows}),
        max_published_cfd_difference=max(abs(r["cfd"]-r["published_cfd"]) for r in rows),
        bootstrap_repeats=repeats, bootstrap_seed=seed, numpy_version=np.__version__)
    (output / "audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return output
