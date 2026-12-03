"""Command-line wrapper for the Project 13 Python interface."""

import argparse
import json

from .api import generate, run, score, search


def _json_or_file(value):
    if value.endswith(".json"):
        with open(value, encoding="utf-8") as handle:
            return json.load(handle)
    return json.loads(value)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="project13_ui")
    commands = parser.add_subparsers(dest="command", required=True)

    generate_parser = commands.add_parser("generate")
    generate_parser.add_argument("--preset", default="v0")
    generate_parser.add_argument("--seed", type=int, default=13)
    generate_parser.add_argument("--out", required=True)

    search_parser = commands.add_parser("search")
    search_parser.add_argument("--fasta", required=True)
    search_parser.add_argument("--refs", required=True)
    search_parser.add_argument("--task", required=True)
    search_parser.add_argument("--out", required=True)

    score_parser = commands.add_parser("score")
    score_parser.add_argument("--search-dir", required=True)
    score_parser.add_argument("--task", required=True)
    score_parser.add_argument("--out", required=True)

    run_parser = commands.add_parser("run")
    run_parser.add_argument("--dataset", required=True)
    run_parser.add_argument("--scope", default="wanted")
    run_parser.add_argument("--out", required=True)

    args = parser.parse_args(argv)
    if args.command == "generate":
        info = generate(args.preset, args.seed, args.out)
        print(f"generated {info['exons']} exon records -> {args.out}")
    elif args.command == "search":
        bundle = search(args.fasta, args.refs, args.task, output_dir=args.out)
        print(f"searched {len(bundle['guides'])} guides -> {args.out}")
    elif args.command == "score":
        result = score(args.search_dir, args.task, output_dir=args.out)
        print(f"{result.run['status']}: {len(result.guides)} guides; {args.out}")
    else:
        result = run(args.dataset, scope=args.scope, output_dir=args.out)
        print(f"{result.run['status']}: {len(result.guides)} guides; {args.out}")
    return 0
