"""Unified command-line wrapper for the Project 13 Python APIs."""

import argparse
import json
from pathlib import Path

from Project13_generating.config import BLOCK_PLANS, PRESETS

from .api import (
    check,
    generate,
    golden_check,
    golden_write,
    import_real,
    label,
    run,
    scan,
    score,
    search,
    sweep,
)


def _json_or_file(value):
    if value is None:
        return None
    path = Path(value)
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    return json.loads(value)


def _presets(value):
    return [part.strip() for part in value.split(",")] if value else None


def _scoring_config(path, s0, i0):
    config = _json_or_file(path) or {}
    if s0 is not None:
        config["s0"] = s0
    if i0 is not None:
        config["i0"] = i0
    return config


def build_parser():
    """Build the single command-line parser exposed by the project."""
    parser = argparse.ArgumentParser(prog="PhyloGuide")
    commands = parser.add_subparsers(dest="command", required=True)

    generate_parser = commands.add_parser("generate")
    generate_parser.add_argument("--preset", choices=sorted(PRESETS), default="v0")
    generate_parser.add_argument("--seed", type=int, default=13)
    generate_parser.add_argument("--blocks", choices=sorted(BLOCK_PLANS))
    generate_parser.add_argument("--out", required=True)

    sweep_parser = commands.add_parser("sweep")
    sweep_parser.add_argument("--preset", choices=sorted(PRESETS), default="v0")
    sweep_parser.add_argument("--seed", type=int, default=13)
    sweep_parser.add_argument("--factors", default="0.5,1,2")
    sweep_parser.add_argument("--grid")
    sweep_parser.add_argument("--out", required=True)

    import_parser = commands.add_parser("import-real")
    import_parser.add_argument("--source", required=True)
    import_parser.add_argument("--target", required=True)
    import_parser.add_argument("--out", required=True)

    for name in ("scan", "label", "check"):
        command = commands.add_parser(name)
        command.add_argument("--dataset", required=True)

    golden_parser = commands.add_parser("golden")
    golden_parser.add_argument("action", choices=("write", "check"))
    golden_parser.add_argument("--path", required=True)
    golden_parser.add_argument("--presets")

    search_parser = commands.add_parser("search")
    search_parser.add_argument("--fasta", required=True)
    search_parser.add_argument("--refs", required=True)
    search_parser.add_argument("--task", required=True)
    search_parser.add_argument("--search-config")
    search_parser.add_argument("--out", required=True)

    score_parser = commands.add_parser("score")
    score_parser.add_argument("--search-dir", required=True)
    score_parser.add_argument("--task", required=True)
    score_parser.add_argument("--scoring-config")
    score_parser.add_argument("--s0", type=float)
    score_parser.add_argument("--i0", type=float)
    score_parser.add_argument("--out", required=True)

    run_parser = commands.add_parser("run")
    run_parser.add_argument("--dataset", required=True)
    run_parser.add_argument("--scope", default="wanted")
    run_parser.add_argument("--search-config")
    run_parser.add_argument("--scoring-config")
    run_parser.add_argument("--s0", type=float)
    run_parser.add_argument("--i0", type=float)
    run_parser.add_argument("--out", required=True)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.command == "generate":
        info = generate(args.preset, args.seed, args.out, args.blocks)
        print(f"generated {info['exons']} exon records -> {args.out}")
    elif args.command == "sweep":
        rows = sweep(
            args.out,
            preset=args.preset,
            seed=args.seed,
            factors=tuple(float(value) for value in args.factors.split(",")),
            grid=args.grid,
        )
        print(f"generated {len(rows)} sweep datasets -> {args.out}")
    elif args.command == "import-real":
        info = import_real(args.source, args.out, args.target)
        print(f"imported {info['records']} exon records -> {args.out}")
    elif args.command == "scan":
        info = scan(args.dataset)
        print(
            f"scanned {info['sites']} sites, {info['candidates']} candidates, "
            f"{info['hits']} near hits"
        )
    elif args.command == "label":
        summaries = label(args.dataset)
        for scope, info in summaries.items():
            print(
                f"[{scope}] {info['candidates']} candidates, "
                f"positives_d0={info['positives_d0']}"
            )
    elif args.command == "check":
        return check(args.dataset)
    elif args.command == "golden":
        presets = _presets(args.presets)
        if args.action == "write":
            digests = golden_write(args.path, presets)
            print(f"refreshed {len(digests)} presets -> {args.path}")
        else:
            problems = golden_check(args.path, presets)
            for problem in problems:
                print(f"CHANGED: {problem}")
            return int(bool(problems))
    elif args.command == "search":
        bundle = search(
            args.fasta,
            args.refs,
            args.task,
            output_dir=args.out,
            search_config=_json_or_file(args.search_config),
        )
        print(f"searched {len(bundle['guides'])} guides -> {args.out}")
    elif args.command == "score":
        result = score(
            args.search_dir,
            args.task,
            output_dir=args.out,
            scoring_config=_scoring_config(
                args.scoring_config, args.s0, args.i0
            ),
        )
        print(f"{result.run['status']}: {len(result.guides)} guides; {args.out}")
    else:
        result = run(
            args.dataset,
            scope=args.scope,
            output_dir=args.out,
            search_config=_json_or_file(args.search_config),
            scoring_config=_scoring_config(
                args.scoring_config, args.s0, args.i0
            ),
        )
        print(f"{result.run['status']}: {len(result.guides)} guides; {args.out}")
        print(f"coverage: {Path(args.out) / 'coverage' / 'coverage.html'}")
    return 0
