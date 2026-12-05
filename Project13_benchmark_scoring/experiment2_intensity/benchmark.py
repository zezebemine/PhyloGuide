"""Experiment 2: production CFD versus published GUIDE-seq read counts."""
import hashlib
import json

import numpy as np
from scipy.stats import spearmanr

from Project13_scoring.cfd import DEFAULT_MANIFEST, load_cfd_tables
from ..common import ROOT, pair_score, read_csv, write_csv
from ..metrics import cluster_interval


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
    source = ROOT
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
