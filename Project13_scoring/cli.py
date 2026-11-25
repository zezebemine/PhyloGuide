"""Score a saved search bundle without importing the search package."""
import argparse

from .guide_scorer import GuideScorer
from .io import load_scoring_config, load_search_bundle, read_json


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compute CFD, CTSI and guide ranks")
    parser.add_argument("--search-dir", required=True, help="Search directory or bundle.json")
    parser.add_argument("--target-definition", required=True)
    parser.add_argument("--scoring-config", help="Optional JSON; s0 and i0 default to 1")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args(argv)
    config = load_scoring_config(args.scoring_config) if args.scoring_config else {}
    result = GuideScorer(config).run(
        load_search_bundle(args.search_dir), read_json(args.target_definition),
        output_dir=args.output_dir)
    print(f"{result.run['status']}: {len(result.guides)} guides; {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
