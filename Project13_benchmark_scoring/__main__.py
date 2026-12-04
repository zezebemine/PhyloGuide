"""Run or plot CFD detection and controlled CTSI/F benchmarks."""
import argparse
from pathlib import Path

from . import DEFAULT_IMAGE, PUBLISHED, RESULTS_ROOT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("run", "plot", "run-synthetic", "plot-synthetic"))
    parser.add_argument("--data", type=Path, default=PUBLISHED / "detection.csv")
    parser.add_argument("--label", default="rerun", help="Local result directory name")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=13)
    parser.add_argument("--results", type=Path, help="Site CSV to plot; defaults to published data")
    parser.add_argument("--image", type=Path, default=DEFAULT_IMAGE)
    args = parser.parse_args()
    if args.command in ("run-synthetic", "plot-synthetic"):
        from .synthetic_control.runner import run_synthetic
        output = run_synthetic(plot_only=args.command == "plot-synthetic")
    elif args.command == "run":
        from .benchmark import run_benchmark
        output = run_benchmark(args.data, RESULTS_ROOT / args.label, args.bootstrap, args.seed)
    else:
        from .plot import plot_detection
        output = plot_detection(args.results or args.data, args.image)
    print(output)


if __name__ == "__main__":
    main()
