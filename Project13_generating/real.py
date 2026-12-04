
from __future__ import annotations

import json
from pathlib import Path

from .tree import compute_depths, leaf_names, parse_newick

COORDINATE_SYSTEM = ("0-based half-open CDS interval; plus strand starts at cds_coord; "
                     "minus strand 20 nt starts three bases after cds_coord")


def _read_exons(path: Path) -> list[dict]:
    exons = []
    header = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        fields = dict(part.split("=", 1) for part in header.split(";"))
        exons.append({
            "taxon": fields["taxon"],
            "gene": fields["gene"],
            "exon": int(fields["exon"]),
            "cds_start": int(fields["cds_start"]),
            "length": len("".join(chunks)),
        })

    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    flush()
    return exons


def import_real(source: Path, destination: Path, target_gene: str) -> dict:
    for required in ("sequences.fasta", "tree.nwk", "groups.tsv"):
        if not (source / required).exists():
            raise FileNotFoundError(f"{required} is missing from {source}")
    exons = _read_exons(source / "sequences.fasta")
    if not exons:
        raise ValueError("no FASTA records found")
    taxa = sorted({row["taxon"] for row in exons})
    taxa_set = set(taxa)
    genes = sorted({row["gene"] for row in exons})

    groups: dict[str, list[str]] = {"wanted": [], "near": [], "far": []}
    for number, line in enumerate((source / "groups.tsv").read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            raise ValueError(f"groups.tsv line {number}: expected 2 columns, got {line!r}")
        taxon, group = parts[0].strip(), parts[1].strip()
        if number == 1 and taxon.lower() in {"taxon", "species", "species_id"}:
            continue
        if taxon not in taxa_set:
            raise ValueError(f"groups.tsv line {number}: unknown taxon {taxon!r}")
        groups.setdefault(group, []).append(taxon)
    if not groups["wanted"]:
        raise ValueError("groups.tsv has no wanted taxa")

    root = parse_newick((source / "tree.nwk").read_text(encoding="utf-8"))
    compute_depths(root)
    tree_taxa = leaf_names(root)
    missing = taxa_set - tree_taxa
    extra = tree_taxa - taxa_set
    if missing:
        raise ValueError(f"tree.nwk is missing taxa present in the FASTA: {sorted(missing)}")
    if extra:
        raise ValueError(f"tree.nwk has taxa absent from the FASTA: {sorted(extra)}")

    scopes_path = source / "scopes.json"
    if scopes_path.exists():
        scopes = json.loads(scopes_path.read_text(encoding="utf-8"))
        for name, members in scopes.items():
            unknown = sorted(set(members) - taxa_set)
            if unknown:
                raise ValueError(f"scopes.json scope {name!r} names unknown taxa: {unknown}")
    else:
        wanted = groups["wanted"]
        scopes = {
            "wanted": wanted,
            "wanted_near": wanted + groups["near"],
            "single": wanted[:1],
        }
    if target_gene not in genes:
        raise ValueError(f"target gene {target_gene!r} not found in the FASTA (genes: {genes})")

    destination.mkdir(parents=True, exist_ok=True)
    (destination / "sequences.fasta").write_bytes((source / "sequences.fasta").read_bytes())
    (destination / "tree.nwk").write_text((source / "tree.nwk").read_text(encoding="utf-8").strip() + "\n",
                                          encoding="utf-8", newline="\n")
    (destination / "groups.tsv").write_text((source / "groups.tsv").read_text(encoding="utf-8"),
                                            encoding="utf-8", newline="\n")

    refs = []
    for row in sorted(exons, key=lambda r: (r["gene"], r["taxon"], r["exon"])):
        refs.append({
            "reference_id": f"{row['taxon']}_{row['gene']}_e{row['exon']}",
            "species_id": row["taxon"],
            "gene_id": row["gene"],
            "exon_rank": row["exon"],
            "cds_start": row["cds_start"],
            "sequence_length": row["length"],
            "assembly_or_source": "real import",
            "coordinate_system": COORDINATE_SYSTEM,
        })
    with (destination / "refs.tsv").open("w", newline="", encoding="utf-8") as handle:
        handle.write("reference_id\tspecies_id\tgene_id\texon_rank\tcds_start\t"
                     "sequence_length\tassembly_or_source\tcoordinate_system\n")
        for row in refs:
            handle.write("\t".join(str(row[key]) for key in (
                "reference_id", "species_id", "gene_id", "exon_rank", "cds_start",
                "sequence_length", "assembly_or_source", "coordinate_system")) + "\n")

    config = {
        "seed": 0,
        "mode": "real",
        "groups": groups,
        "newick": (source / "tree.nwk").read_text(encoding="utf-8").strip(),
        "target_gene": target_gene,
        "scopes": scopes,
        "genes": [],
        "gc": None,
        "intron_rate": None,
        "rho_indel": None,
        "min_exon_len": None,
        "depth": None,
    }
    (destination / "config.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8", newline="\n")

    meta = {
        "mode": "real",
        "source": str(source),
        "n_taxa": len(taxa),
        "n_records": len(exons),
        "target_gene": target_gene,
        "notes": {
            "truth": "not generated: a real dataset has no authoritative labels",
            "use": "run `scan` to index sites; `label` will derive a *reference* table if you ask for it",
        },
    }
    (destination / "meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8", newline="\n")

    (destination / "rules.json").write_text(json.dumps({
        "rule": "mismatch", "proximal_prefix": 12, "d_levels": [0, 1, 2],
        "coverage": "all_scope_exact",
    }, indent=2) + "\n", encoding="utf-8", newline="\n")
    return {"taxa": len(taxa), "records": len(exons), "scopes": list(scopes)}
