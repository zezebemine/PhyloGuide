"""Python API for exhaustive reference scans, labels, and checks."""

import json
import shutil
from pathlib import Path

from Project13_generating.io import read_fasta, read_table, write_table

from .check import check_dataset
from .label import DEFAULT_RULE, TRUTH_FIELDS, label_scope, target_definition
from .scan import candidates, enumerate_sites, near_hits

SITE_FIELDS = [
    "spacer",
    "pam",
    "strand",
    "taxon",
    "gene",
    "exon",
    "chrom_start",
    "cds_coord",
    "spacer_start",
    "spacer_end",
]
HIT_FIELDS = [
    "spacer",
    "taxon",
    "gene",
    "exon",
    "strand",
    "pam",
    "cds_coord",
    "spacer_start",
    "spacer_end",
    "distal_mismatches",
    "mismatch_positions",
    "mismatch_changes",
]


def scan_dataset(dataset_dir):
    """Exhaustively scan a dataset and write sites, candidates, and hits."""
    dataset_dir = Path(dataset_dir)
    config = json.loads(
        (dataset_dir / "config.json").read_text(encoding="utf-8")
    )
    sites = enumerate_sites(read_fasta(dataset_dir / "sequences.fasta"))
    candidate_sequences = candidates(sites, config["target_gene"])
    hits = near_hits(candidate_sequences, sites)
    write_table(
        dataset_dir / "sites.tsv",
        SITE_FIELDS,
        [site.__dict__ for site in sites],
    )
    write_table(
        dataset_dir / "candidates.tsv",
        ["spacer"],
        [{"spacer": sequence} for sequence in candidate_sequences],
    )
    write_table(dataset_dir / "hits.tsv", HIT_FIELDS, hits)
    return {
        "sites": len(sites),
        "candidates": len(candidate_sequences),
        "hits": len(hits),
    }


def label_dataset(dataset_dir):
    """Derive truth tables for every configured phylogenetic scope."""
    dataset_dir = Path(dataset_dir)
    config = json.loads(
        (dataset_dir / "config.json").read_text(encoding="utf-8")
    )
    target_gene = config["target_gene"]
    for entry in sorted(dataset_dir.iterdir()):
        if (
            entry.is_dir()
            and entry.name not in config["scopes"]
            and (entry / "scope.txt").exists()
        ):
            shutil.rmtree(entry)

    all_taxa = tuple(
        taxon
        for group in ("wanted", "near", "far")
        for taxon in config["groups"][group]
    )
    rule = json.loads(
        (dataset_dir / "rules.json").read_text(encoding="utf-8")
    )
    candidate_sequences = [
        row["spacer"] for row in read_table(dataset_dir / "candidates.tsv")
    ]
    hits = read_table(dataset_dir / "hits.tsv")
    for hit in hits:
        for name in (
            "distal_mismatches",
            "cds_coord",
            "spacer_start",
            "spacer_end",
        ):
            hit[name] = int(hit[name])

    summaries = {}
    for scope_name, scope in config["scopes"].items():
        directory = dataset_dir / scope_name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "scope.txt").write_text(
            "".join(f"{taxon}\n" for taxon in scope),
            encoding="utf-8",
            newline="\n",
        )
        definition = target_definition(tuple(scope), all_taxa, target_gene)
        (directory / "target_definition.json").write_text(
            json.dumps(definition, indent=2) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        rows = label_scope(
            candidate_sequences,
            hits,
            tuple(scope),
            target_gene,
            rule,
        )
        write_table(directory / "truth.tsv", TRUTH_FIELDS, rows)
        summaries[scope_name] = {
            "candidates": len(rows),
            "positives_d0": sum(int(row["positive_d0"]) for row in rows),
        }
    return summaries


def prepare_reference_dataset(dataset_dir):
    """Run exhaustive scanning, truth labelling, and consistency checks."""
    scan_summary = scan_dataset(dataset_dir)
    label_summary = label_dataset(dataset_dir)
    check_status = check_dataset(dataset_dir)
    return {
        "scan": scan_summary,
        "labels": label_summary,
        "check_status": check_status,
    }
