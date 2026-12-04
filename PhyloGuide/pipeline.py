"""Adapters used by the external Project 13 interface."""

import json
from pathlib import Path

from Project13_generating.io import read_table
from Project13_scoring.io import read_json
from Project13_searching.candidate_searcher import iter_fasta_references


def load_generated_inputs(dataset_dir, scope="wanted", stream=False):
    """Convert generated files into searching references and a task."""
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
        "target_gene_ids_by_species": {
            species: [config["target_gene"]] for species in taxa
        },
    }
    return genes, task


def write_json_stream(records, path):
    """Write an iterable as a JSON array while yielding each record."""
    with Path(path).open("w", encoding="utf-8") as handle:
        handle.write("[\n")
        for number, record in enumerate(records):
            if number:
                handle.write(",\n")
            json.dump(record, handle, ensure_ascii=False, indent=2)
            yield record
        handle.write("\n]\n")
