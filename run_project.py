"""Connect generation, searching and scoring without coupling their modules."""
import argparse
import json
from pathlib import Path

from Project13_generating import DatasetGenerator
from Project13_generating.io import read_table
from Project13_searching import CandidateSearcher
from Project13_searching.candidate_searcher import iter_fasta_references
from Project13_scoring import GuideScorer
from Project13_scoring.io import read_json


def load_generated_inputs(dataset_dir, scope="wanted", stream=False):
    """Convert exon FASTA records and a selected species scope into search inputs."""
    root = Path(dataset_dir)
    config = read_json(root / "config.json")
    reference_rows = read_table(root / "refs.tsv")
    genes = iter_fasta_references(
        root / "sequences.fasta", root / "refs.tsv"
    )
    if not stream:
        genes = list(genes)
    taxa = sorted({row["species_id"] for row in reference_rows})
    wanted = config["scopes"][scope]
    task = {
        "wanted_species": wanted,
        "unwanted_species": [species for species in taxa if species not in wanted],
        "target_orthogroup": config["target_gene"],
        "target_gene_ids_by_species": {species: [config["target_gene"]] for species in taxa},
    }
    return genes, task


def record_genes(genes, path):
    """Write a JSON array while yielding each reference to the searcher."""
    with Path(path).open("w", encoding="utf-8") as handle:
        handle.write("[\n")
        for number, gene in enumerate(genes):
            if number:
                handle.write(",\n")
            json.dump(gene, handle, ensure_ascii=False, indent=2)
            yield gene
        handle.write("\n]\n")


def run_project(genes, task, output_dir, search_config=None, scoring_config=None):
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    (root / "task.json").write_text(
        json.dumps(task, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    searcher = CandidateSearcher(**(search_config or {}))
    bundle = searcher.run(
        record_genes(genes, root / "genes.json"),
        task["wanted_species"],
        task["target_gene_ids_by_species"],
    )
    (root / "bundle.json").write_text(
        json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8")
    return GuideScorer(scoring_config).run(bundle, task, output_dir=root / "scoring")


def main():
    parser = argparse.ArgumentParser(description="Run generation / search / CFD and CTSI scoring")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--genes", help="Existing search-input JSON array; also supply --task")
    source.add_argument("--dataset", help="Existing generator dataset directory")
    source.add_argument("--generate", choices=("v0", "v1", "v2", "v3"), help="Generate a dataset first")
    parser.add_argument("--task", help="Explicit species and gene definition; overrides dataset scope")
    parser.add_argument("--seed", type=int, default=13)
    parser.add_argument("--scope", default="wanted", help="Dataset scope: wanted / wanted_near / single")
    parser.add_argument("--search-config", help="Optional CandidateSearcher settings as JSON")
    parser.add_argument("--s0", type=float, default=1, help="S penalty scale (positive, default: 1)")
    parser.add_argument("--i0", type=float, default=1, help="I penalty scale (positive, default: 1)")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    if args.genes:
        genes, task = read_json(args.genes), read_json(args.task)
    else:
        dataset = Path(args.dataset) if args.dataset else Path(args.output_dir) / "dataset"
        if args.generate:
            DatasetGenerator(args.generate, args.seed).run(dataset)
        genes, task = load_generated_inputs(dataset, args.scope, stream=True)
        if args.task:
            task = read_json(args.task)
    result = run_project(
        genes, task, args.output_dir,
        search_config=read_json(args.search_config) if args.search_config else None,
        scoring_config={"s0": args.s0, "i0": args.i0})
    print(f"{result.run['status']}: {len(result.guides)} guides; {args.output_dir}")


if __name__ == "__main__":
    main()
