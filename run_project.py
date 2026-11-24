"""Connect two independent modules using their public classes and a dictionary."""
import argparse
import json
from pathlib import Path

from Project13_searching import CandidateSearcher
from project13.scoring import GuideScorer
from project13.scoring.io import read_json


def run_project(genes, task, output_dir, search_config=None, scoring_config=None):
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    searcher = CandidateSearcher(**(search_config or {}))
    bundle = searcher.run(
        genes, task["wanted_species"], task["target_gene_ids_by_species"])
    (root / "bundle.json").write_text(
        json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8")
    return GuideScorer(scoring_config).run(bundle, task, output_dir=root / "scoring")


def main():
    parser = argparse.ArgumentParser(description="Run search followed by CFD / CTSI scoring")
    parser.add_argument("--genes", required=True, help="JSON array of reference records")
    parser.add_argument("--task", required=True, help="JSON target species and gene definition")
    parser.add_argument("--search-config", help="Optional CandidateSearcher settings as JSON")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    result = run_project(
        read_json(args.genes), read_json(args.task), args.output_dir,
        read_json(args.search_config) if args.search_config else None)
    print(f"{result.run['status']}: {len(result.guides)} guides; {args.output_dir}")


if __name__ == "__main__":
    main()
