"""Run experiment 3 with this checkout's searching and scoring modules."""
import subprocess
import sys

from . import DEFAULT_IMAGE, HERE, RESULTS
from ..common import REPOSITORY


def run_synthetic(plot_only=False, image=None):
    image = image.resolve() if image is not None else DEFAULT_IMAGE
    steps = ["plot"] if plot_only else [
        "generate_data",
        "benchmark",
        "evaluate_order",
        "analyze_rank_changes",
        "plot",
    ]
    for step in steps:
        print("Running experiment 3: " + step, flush=True)
        module = f"Project13_benchmark_scoring.experiment3_synthetic.{step}"
        command = [sys.executable, "-B", "-X", "utf8", "-m", module]
        if step == "plot":
            command.extend(["--image", str(image)])
        subprocess.run(command, cwd=REPOSITORY, check=True)
    if not plot_only:
        subprocess.run([
            sys.executable, "-B", "-X", "utf8", "-m", "unittest", "discover",
            "-s", str(HERE), "-t", str(REPOSITORY), "-p", "test_*.py", "-v",
        ], cwd=REPOSITORY, check=True)
    return image if plot_only else RESULTS
