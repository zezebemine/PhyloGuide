"""Prepare data, measure current code, or regenerate the final figures."""

import argparse
from pathlib import Path

from . import BenchmarkConfig, BenchmarkRunner
from .config import DATA_ROOT, PUBLISHED_DATA, RESULTS_ROOT, TOOLS_ROOT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "run", "plot"))
    parser.add_argument("--suite", choices=("simulation", "real"), default="simulation")
    parser.add_argument("--label", help="New result version, e.g. memory_optimized")
    parser.add_argument("--data", type=Path, default=DATA_ROOT)
    parser.add_argument("--results-root", type=Path, default=RESULTS_ROOT)
    parser.add_argument("--results", type=Path, help="Final CSV for plotting")
    parser.add_argument("--panel-c", type=Path, help="Measured factor-level CSV for panels B and C")
    parser.add_argument("--image", type=Path, help="Output image path, e.g. benchmark.svg (default: PNG)")
    parser.add_argument("--seeds", nargs="+", type=int, default=[13, 29, 47])
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--external-repeats", type=int, default=3)
    parser.add_argument(
        "--real-repeats",
        type=int,
        default=3,
        help="Fresh repeats per method for the single full real case",
    )
    parser.add_argument("--timeout", type=float, default=900)
    parser.add_argument(
        "--limit", type=int, help="Run only the first N frozen inputs for a smoke test"
    )
    parser.add_argument("--swoffinder", type=Path, default=TOOLS_ROOT / "SWOffinder")
    parser.add_argument(
        "--blast-bin", type=Path, default=TOOLS_ROOT / "ncbi-blast-2.17.0+" / "bin"
    )
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    runner = BenchmarkRunner(
        BenchmarkConfig(
            data_root=args.data.resolve(),
            results_root=args.results_root.resolve(),
            swoffinder=args.swoffinder.resolve(),
            blast_bin=args.blast_bin.resolve(),
            java=args.java,
            seeds=tuple(args.seeds),
            repeats=args.repeats,
            external_repeats=args.external_repeats,
            real_repeats=args.real_repeats,
            timeout=args.timeout,
        )
    )
    if args.command == "prepare":
        output = runner.prepare(args.suite)
    elif args.command == "run":
        output = runner.run(args.suite, args.label, args.limit)
    else:
        results = args.results
        panel_c = args.panel_c
        if panel_c is not None and args.suite != "simulation":
            parser.error("--panel-c requires the simulation suite")
        if results is None and args.results_root.resolve() == RESULTS_ROOT:
            results = PUBLISHED_DATA / args.suite / f"{args.suite}.csv"
            if args.suite == "simulation":
                panel_c = panel_c or PUBLISHED_DATA / "simulation" / "panel_c.csv"
        if results is None:
            results = args.results_root / "baseline" / f"{args.suite}.csv"
        output = runner.plot(args.suite, results, args.image, panel_c)
    print(output)


if __name__ == "__main__":
    main()
