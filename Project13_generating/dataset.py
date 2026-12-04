"""Build generated datasets from a prepared simulation configuration."""

import json
from pathlib import Path

from . import __version__
from .config import save_config
from .evolve import evolve_all
from .io import write_fasta, write_table
from .records import exon_records
from .rules import DEFAULT_RULE
from .scenarios import apply_similar_copies, as_json as scenarios_json
from .tree import check_ultrametric, find_clade, leaf_names, to_newick

REF_FIELDS = [
    "reference_id",
    "species_id",
    "gene_id",
    "exon_rank",
    "cds_start",
    "sequence_length",
    "assembly_or_source",
    "coordinate_system",
]
COORDINATE_SYSTEM = (
    "0-based half-open CDS interval; plus strand starts at cds_coord; "
    "minus strand 20 nt starts three bases after cds_coord"
)


def build_dataset(config, output_dir):
    """Generate sequences and metadata from one simulation configuration."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    evolved = evolve_all(config)
    root = evolved["root"]
    leaf_set = leaf_names(root)
    for group, taxa in config.groups.items():
        missing = [taxon for taxon in taxa if taxon not in leaf_set]
        if missing:
            raise ValueError(
                f"group {group} names taxa that are not in the tree: {missing}"
            )
    depth_table = check_ultrametric(root)
    for scope, taxa in config.scopes.items():
        missing = [taxon for taxon in taxa if taxon not in leaf_set]
        if missing:
            raise ValueError(
                f"scope {scope} names taxa that are not in the tree: {missing}"
            )
        if find_clade(root, taxa) is None:
            raise ValueError(f"scope {scope} is not a clade of the tree")

    copies, skipped_copies = apply_similar_copies(evolved, config)
    exons = exon_records(evolved, config)

    posmap_problems = 0
    posmap_inserted = 0
    for result in evolved["genes"].values():
        for name, posmap in result["posmaps"].items():
            alive = [value for value in posmap if value >= 0]
            if alive != sorted(alive) or len(set(alive)) != len(alive):
                posmap_problems += 1
            elif alive and max(alive) >= result["lengths"][name]:
                posmap_problems += 1
            else:
                inserted = result["lengths"][name] - len(alive)
                posmap_inserted += inserted
                if inserted < 0:
                    posmap_problems += 1

    write_fasta(output_dir / "sequences.fasta", exons)
    references = []
    for exon in sorted(exons, key=lambda item: (item.gene, item.taxon, item.index)):
        references.append(
            {
                "reference_id": f"{exon.taxon}_{exon.gene}_e{exon.index}",
                "species_id": exon.taxon,
                "gene_id": exon.gene,
                "exon_rank": exon.index,
                "cds_start": exon.cds_start,
                "sequence_length": len(exon.sequence),
                "assembly_or_source": f"simulated seed {config.seed}",
                "coordinate_system": COORDINATE_SYSTEM,
            }
        )
    write_table(output_dir / "refs.tsv", REF_FIELDS, references)
    (output_dir / "tree.nwk").write_text(
        to_newick(root) + "\n", encoding="utf-8", newline="\n"
    )
    groups = [
        (taxon, group)
        for group in ("wanted", "near", "far")
        for taxon in config.groups[group]
    ]
    write_table(
        output_dir / "groups.tsv",
        ["taxon", "group"],
        [{"taxon": taxon, "group": group} for taxon, group in groups],
    )
    save_config(config, output_dir / "config.json")
    (output_dir / "rules.json").write_text(
        json.dumps(DEFAULT_RULE, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    (output_dir / "scenarios.json").write_text(
        json.dumps(scenarios_json(copies, skipped_copies), indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    stats = {gene: evolved["genes"][gene]["stats"] for gene in evolved["genes"]}
    meta = {
        "version": __version__,
        "tip_depths": depth_table,
        "gene_lengths": {
            gene: {
                taxon: evolved["genes"][gene]["lengths"][taxon]
                for taxon in evolved["genes"][gene]["lengths"]
            }
            for gene in evolved["genes"]
        },
        "exons": {
            gene: {
                taxon: [list(interval) for interval in evolved["genes"][gene]["exons"][taxon]]
                for taxon in evolved["genes"][gene]["exons"]
            }
            for gene in evolved["genes"]
        },
        "blocks": {
            gene: {
                taxon: [list(interval) for interval in evolved["genes"][gene]["blocks"][taxon]]
                for taxon in evolved["genes"][gene]["blocks"]
            }
            for gene in evolved["genes"]
        },
        "stats": stats,
        "posmap_problems": posmap_problems,
        "posmap_inserted": posmap_inserted,
        "scenarios": [copy.id for copy in copies],
        "scenario_skips": skipped_copies,
        "ancestor_stops_repaired": {
            gene: evolved["genes"][gene]["ancestor_stops_repaired"]
            for gene in evolved["genes"]
        },
        "notes": {
            "tree": "hand-written, ultrametric; branch length = mutation budget",
            "labels": "none at generation time",
        },
    }
    (output_dir / "meta.json").write_text(
        json.dumps(meta, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    return {"exons": len(exons), "taxa": sum(len(group) for group in config.groups.values())}
