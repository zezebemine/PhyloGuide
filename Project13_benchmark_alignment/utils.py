"""Shared benchmark file handling, summary statistics and tool-input preparation."""

import csv
import hashlib
import json
import statistics
from pathlib import Path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n")


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def digest_rows(rows):
    """Hash a multiset, preserving duplicates while ignoring output order."""
    encoded = sorted(
        json.dumps(row, sort_keys=True, separators=(",", ":")) for row in rows
    )
    digest = hashlib.sha256()
    for row in encoded:
        digest.update(row.encode())
        digest.update(b"\n")
    return digest.hexdigest()


def summarize(rows):
    result, groups = [], {}
    for row in rows:
        groups.setdefault(
            (row["suite"], row["axis"], row["value"], row["method"]), []
        ).append(row)
    metrics = (
        "build_seconds",
        "native_query_seconds",
        "postprocess_seconds",
        "query_seconds",
        "total_seconds",
        "peak_tree_rss_sampled_mib",
        "worker_peak_rss_mib",
        "native_child_peak_rss_mib",
        "site_recall",
        "site_precision",
        "alignment_recall",
        "alignment_precision",
        "target_site_recall",
        "other_gene_specificity",
        "other_taxon_specificity",
        "reference_off_target_hits",
        "pam_sites_per_kb",
        "tp_sites",
        "fp_sites",
        "fn_sites",
        "reference_sites",
        "predicted_sites",
        "gap_free_site_recall",
        "rna_site_recall",
        "dna_site_recall",
        "rna_only_site_recall",
        "dna_only_site_recall",
        "candidate_count",
        "pam_sites",
        "dna_bp",
        "index_disk_bytes",
    )
    for (suite, axis, value, method), group in groups.items():
        seeds = sorted({r["seed"] for r in group})
        out = dict(
            suite=suite,
            axis=axis,
            value=value,
            method=method,
            seeds=len(seeds),
            runs=len(group),
        )
        for metric in metrics:
            medians = []
            for seed in seeds:
                values = [
                    r[metric]
                    for r in group
                    if r["seed"] == seed and r.get(metric) is not None
                ]
                if values:
                    medians.append(statistics.median(values))
            out[metric] = statistics.median(medians) if medians else None
            out[metric + "_min"] = min(medians) if medians else None
            out[metric + "_max"] = max(medians) if medians else None
        result.append(out)
    return result


def prepare_files(payload, destination):
    from Project13_searching.candidate_builder import find_pam_sites

    destination.mkdir(parents=True, exist_ok=True)
    (destination / "references.fasta").write_text(
        "".join(
            f">R{i}\n{gene['sequence']}\n" for i, gene in enumerate(payload["genes"])
        )
    )
    (destination / "guides.fasta").write_text(
        "".join(
            f">{guide['guide_id']}\n{guide['guide_seq']}\n"
            for guide in payload["guides"]
        )
    )
    write_json(
        destination / "guides.json",
        {g["guide_id"]: g["guide_seq"] for g in payload["guides"]},
    )
    return dict(
        candidate_count=len(payload["guides"]),
        pam_sites=sum(
            1 for gene in payload["genes"] for _ in find_pam_sites(gene["sequence"])
        ),
        dna_bp=sum(len(gene["sequence"]) for gene in payload["genes"]),
        references=len(payload["genes"]),
    )
