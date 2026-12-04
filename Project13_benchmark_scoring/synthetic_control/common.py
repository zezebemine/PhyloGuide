"""Shared paths and small TSV helpers. Production modules stay independent."""
import csv
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("PROJECT13_ROOT", HERE.parents[1]))
FIGURES = HERE.parents[1] / "benchmark_figures"
RESULTS = FIGURES / "scoring_results" / "experiment3"
sys.path.insert(0, str(ROOT))
VALUES = [0.1, 0.2, 0.5, 1, 2, 5, 10]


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
