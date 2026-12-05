"""Shared paths, file helpers and published-pair CFD calculation."""
import csv
import hashlib
import json
import os
import sys
from pathlib import Path
from types import SimpleNamespace

PACKAGE_ROOT = Path(__file__).resolve().parent
REPOSITORY = PACKAGE_ROOT.parent
ROOT = Path(os.environ.get("PROJECT13_ROOT", REPOSITORY))
if ROOT != REPOSITORY:
    sys.path.insert(0, str(ROOT))
FIGURES_ROOT = REPOSITORY / "benchmark_results" / "figures"
RESULTS_ROOT = REPOSITORY / "benchmark_results" / "results"
DETECTION_INPUT = PACKAGE_ROOT / "experiment1_detection/data/detection.csv"
INTENSITY_INPUT = PACKAGE_ROOT / "experiment2_intensity/data/elevation.csv"
DETECTION_RESULTS = RESULTS_ROOT / "experiment1"
INTENSITY_RESULTS = RESULTS_ROOT / "experiment2"
SYNTHETIC_RESULTS = RESULTS_ROOT / "experiment3"
DEFAULT_IMAGE = FIGURES_ROOT / "scoring_benchmark1.png"
VALUES = [0.1, 0.2, 0.5, 1, 2, 5, 10]


def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair_score(guide, target, tables):
    """Score known 20+3 nt pairs without a genome search or bulge alignment."""
    from Project13_scoring.cfd import calculate_site_cfd
    from Project13_searching.aligner import align_with_gaps
    alignment = next(align_with_gaps(guide, target[:20], max_edit_distance=20,
                                   max_total_bulge_nt=0))
    hit = SimpleNamespace(pam=target[-3:], bulge_count=0,
                          mismatch_details=alignment["mismatch_details"])
    return calculate_site_cfd(hit, tables).cfd, alignment["mismatch_count"]


def write_tsv(path, rows):
    rows = list(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with path.open(encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))
