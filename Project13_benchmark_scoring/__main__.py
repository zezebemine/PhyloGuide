"""Run or plot the three scoring benchmark experiments."""
import argparse
from pathlib import Path

from .common import (
    DEFAULT_IMAGE, DETECTION_INPUT, DETECTION_RESULTS, FIGURES_ROOT,
    INTENSITY_INPUT, INTENSITY_RESULTS,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("run", "plot", "run-intensity", "plot-intensity",
                                            "run-synthetic", "plot-synthetic"))
    parser.add_argument("--data", type=Path, help="Source CSV; defaults to the experiment's published inputs")
    parser.add_argument("--label", default="rerun", help="Local result directory name")
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=13)
    parser.add_argument("--results", type=Path, help="Saved results to plot")
    parser.add_argument("--image", type=Path, help="Output image path, e.g. scoring_benchmark1.svg (default: PNG)")
    args = parser.parse_args()
    if args.command in ("run-synthetic", "plot-synthetic"):
        from .experiment3_synthetic.runner import run_synthetic
        output = run_synthetic(plot_only=args.command == "plot-synthetic", image=args.image)
    elif args.command == "run-intensity":
        from .experiment2_intensity.benchmark import run_intensity
        output = run_intensity(args.data or INTENSITY_INPUT,
                               INTENSITY_RESULTS / args.label, args.bootstrap, args.seed)
    elif args.command == "plot-intensity":
        from .experiment2_intensity.plot import plot_intensity
        output = plot_intensity(args.results or INTENSITY_RESULTS,
                                args.image or FIGURES_ROOT / "scoring_benchmark2.png")
    elif args.command == "run":
        from .experiment1_detection.benchmark import run_benchmark
        output = run_benchmark(args.data or DETECTION_INPUT,
                               DETECTION_RESULTS / args.label, args.bootstrap, args.seed)
    else:
        from .experiment1_detection.plot import plot_detection
        output = plot_detection(args.results or DETECTION_RESULTS / "detection.csv",
                                args.image or DEFAULT_IMAGE)
    print(output)


if __name__ == "__main__":
    main()
