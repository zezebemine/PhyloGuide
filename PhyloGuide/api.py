"""External Python interface for the Project 13 modules."""

import json
from pathlib import Path

from Project13_generating import (
    DatasetGenerator,
    import_real_dataset,
    sweep_datasets,
)
from Project13_generating.golden import check_golden, write_golden
from Project13_generating.refscan import (
    check_dataset,
    label_dataset,
    scan_dataset,
)
from Project13_scoring import GuideScorer
from Project13_scoring.io import load_search_bundle, read_json
from Project13_searching import CandidateSearcher

from .coverage import plot_coverage
from .pipeline import load_generated_inputs, write_json_stream


def generate(preset="v0", seed=13, output_dir="generated_data", blocks=None):
    """Generate an independent dataset and return its generation summary."""
    return DatasetGenerator(preset=preset, seed=seed, blocks=blocks).run(
        output_dir
    )


def sweep(
    output_dir,
    *,
    preset="v0",
    seed=13,
    factors=(0.5, 1.0, 2.0),
    grid=None,
):
    """Generate, label, and summarize a parameter sweep."""
    return sweep_datasets(
        output_dir,
        preset=preset,
        seed=seed,
        factors=factors,
        grid=grid,
    )


def import_real(source_dir, output_dir, target_gene):
    """Import an existing FASTA/tree dataset into the generated-data format."""
    return import_real_dataset(
        Path(source_dir), Path(output_dir), target_gene
    )


def scan(dataset_dir):
    """Create exhaustive reference site, candidate, and hit tables."""
    return scan_dataset(dataset_dir)


def label(dataset_dir):
    """Create reference truth tables for every configured scope."""
    return label_dataset(dataset_dir)


def check(dataset_dir):
    """Check a generated or imported dataset for consistency."""
    return check_dataset(dataset_dir)


def golden_write(path, presets=None):
    """Refresh stored generation digests."""
    return write_golden(path, presets)


def golden_check(path, presets=None):
    """Return generation digest differences."""
    return check_golden(path, presets)


def search(
    fasta_path,
    references_path,
    task,
    *,
    output_dir=None,
    search_config=None,
):
    """Search FASTA references and optionally write a search bundle."""
    task = read_task(task)
    searcher = CandidateSearcher(**(search_config or {}))
    bundle = searcher.run_from_files(
        fasta_path=fasta_path,
        references_path=references_path,
        wanted_species=task["wanted_species"],
        target_genes_by_species=task["target_gene_ids_by_species"],
    )
    if output_dir is not None:
        write_search_output(bundle, task, output_dir)
    return bundle


def score(bundle, task, *, output_dir=None, scoring_config=None):
    """Score a search bundle or bundle path and optionally write results."""
    task = read_task(task)
    if isinstance(bundle, (str, Path)):
        bundle = load_search_bundle(bundle)
    return GuideScorer(scoring_config).run(
        bundle,
        task,
        output_dir=output_dir,
    )


def run(
    dataset_dir,
    *,
    scope="wanted",
    output_dir="output",
    search_config=None,
    scoring_config=None,
):
    """Run searching and scoring from a generated dataset directory."""
    genes, task = load_generated_inputs(dataset_dir, scope=scope, stream=True)
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    (root / "tree.nwk").write_text(
        (Path(dataset_dir) / "tree.nwk").read_text(encoding="utf-8-sig"), encoding="utf-8"
    )
    (root / "task.json").write_text(
        json.dumps(task, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    searcher = CandidateSearcher(**(search_config or {}))
    bundle = searcher.run(
        write_json_stream(genes, root / "genes.json"),
        task["wanted_species"],
        task["target_gene_ids_by_species"],
    )
    (root / "bundle.json").write_text(
        json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    result = GuideScorer(scoring_config).run(
        bundle,
        task,
        output_dir=root / "scoring",
    )
    plot_coverage(root / "tree.nwk", result, root / "coverage")
    return result


def read_task(task):
    """Read a task dictionary or a JSON task path."""
    if isinstance(task, (str, Path)):
        return read_json(task)
    return task


def write_search_output(bundle, task, output_dir):
    """Write a search bundle and its task definition to a directory."""
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    (root / "bundle.json").write_text(
        json.dumps(bundle, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    (root / "task.json").write_text(
        json.dumps(task, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return root / "bundle.json"
