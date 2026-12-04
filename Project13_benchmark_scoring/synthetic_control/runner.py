"""Run experiment 3 with this checkout's searching and scoring modules."""
from pathlib import Path
import subprocess
import sys

from .common import FIGURES, RESULTS


def run_synthetic(plot_only=False):
    here = Path(__file__).resolve().parent
    steps = ["plot_results.py"] if plot_only else [
        "generate_data.py",
        "benchmark.py",
        "evaluate_order.py",
        "analyze_rank_changes.py",
        "plot_results.py",
        "write_report.py",
    ]
    for script in steps:
        print("Running experiment 3: " + script, flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(here/script)], check=True)
    if not plot_only:
        subprocess.run([
            sys.executable, "-B", "-X", "utf8", "-m", "unittest", "discover",
            "-s", str(here), "-p", "test_*.py", "-v",
        ], check=True)
    return FIGURES / "scoring_benchmark3.png" if plot_only else RESULTS / "RESULTS.md"
