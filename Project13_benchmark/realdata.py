"""Prepare the fixed real-data case and summarize its recovered and missed sites."""

import hashlib
import json
from pathlib import Path
import re
import statistics

from Project13_generating.tree import (
    Node,
    parse_newick,
    leaf_names,
    find_clade,
    to_newick,
)
from Project13_searching.candidate_builder import find_pam_sites
from .adapters.normalize import revcomp, site_key
from .config import REAL_DATA, METHODS
from .utils import read_json, write_json, sha256

SPECIES = (
    "pan_troglodytes",
    "pan_paniscus",
    "homo_sapiens",
    "gorilla_gorilla",
    "pongo_abelii",
    "nomascus_leucogenys",
)
GENES = ("HBB", "HBD", "HPRT1")

WANTED = ("pan_troglodytes", "pan_paniscus")
CASE = dict(species=6, background_genes=2, guides=48)
CASE_NAME = "species6_background_genes2_guides48"


def prune_tree(node, wanted):
    if node.is_leaf:
        return Node(node.name, node.length) if node.name in wanted else None
    children = [
        child for c in node.children if (child := prune_tree(c, wanted)) is not None
    ]
    if not children:
        return None
    if len(children) == 1:
        children[0].length += node.length
        return children[0]
    result = Node("", node.length)
    for child in children:
        result.add(child)
    return result


def local_intervals(tx, locus):
    left = locus["start_1based"]
    exons = sorted((e["start"] - left, e["end"] - left + 1) for e in tx["Exon"])
    protein = tx["Translation"]
    a, b = protein["start"], protein["end"]
    cds = sorted(
        (max(e["start"], a) - left, min(e["end"], b) - left + 1)
        for e in tx["Exon"]
        if max(e["start"], a) <= min(e["end"], b)
    )
    return exons, cds


def split_reference(sequence, exons, cds, metadata):
    """Exact ACGT runs, each with its chromosome offset; no unknown-base substitution."""
    refs = []
    for number, match in enumerate(re.finditer("[ACGT]+", sequence), 1):
        start, end = match.span()
        if end - start < 23:
            continue  # No full20nt+PAM can exist in this run.
        clipped_exons = [
            (max(a, start) - start, min(b, end) - start)
            for a, b in exons
            if max(a, start) < min(b, end)
        ]
        clipped_cds = [
            (max(a, start) - start, min(b, end) - start)
            for a, b in cds
            if max(a, start) < min(b, end)
        ]
        reference_id = f"{metadata['species']}_{metadata['orthogroup']}_segment{number}"
        tx = dict(
            transcript_id=metadata["canonical_transcript"],
            strand="+" if metadata["strand"] == 1 else "-",
            exons=clipped_exons,
            cds=clipped_cds,
        )
        refs.append(
            dict(
                reference_id=reference_id,
                species=metadata["species"],
                gene=metadata["orthogroup"],
                sequence=sequence[start:end],
                transcripts=[tx] if clipped_exons else [],
                genomic_start_0based=metadata["start_1based"] - 1 + start,
                source_locus_offset=start,
                gene_id=metadata["gene_id"],
                chromosome=metadata["chromosome"],
                assembly=metadata["assembly"],
            )
        )
    return refs


def master(root=REAL_DATA):
    root = Path(root)
    loci = json.loads((root / "loci.json").read_text())
    refs = []
    pool = set()
    origins = {}
    cds_checks = []
    for locus in loci:
        stem = f"{locus['species']}_{locus['orthogroup']}"
        lookup = json.loads((root / "downloads" / f"{stem}_lookup.json").read_text())
        sequence = (
            (root / "downloads" / f"{stem}_genomic.txt").read_text().strip().upper()
        )
        tx = next(
            t for t in lookup["Transcript"] if t["id"] == locus["canonical_transcript"]
        )
        exons, cds = local_intervals(tx, locus)
        assert all(0 <= a < b <= len(sequence) for a, b in exons + cds)
        spliced = "".join(sequence[a:b] for a, b in cds)
        if locus["strand"] == -1:
            spliced = revcomp(spliced)
        expected = (
            (root / "downloads" / f"{stem}_canonical_cds.txt")
            .read_text()
            .strip()
            .upper()
        )
        # Ensembl translation bounds omit the terminal stop; sequence/type=cds
        # includes it. Only that documented 3nt terminal difference is allowed.
        stop_extra = (
            len(expected) == len(spliced) + 3
            and expected[:-3] == spliced
            and expected[-3:] in ("TAA", "TAG", "TGA")
        )
        assert spliced == expected or stop_extra, (
            stem,
            "CDS disagrees with genome coordinates",
            len(spliced),
            len(expected),
        )
        cds_checks.append(
            dict(
                locus=stem,
                coordinate_cds_bp=len(spliced),
                api_cds_bp=len(expected),
                terminal_stop_extra=stop_extra,
            )
        )
        fragments = split_reference(sequence, exons, cds, locus)
        refs.extend(fragments)
        locus["reference_fragments"] = len(fragments)
        locus["searched_bp"] = sum(len(f["sequence"]) for f in fragments)
        locus["coding_bp"] = len(spliced)
        if locus["species"] in WANTED and locus["orthogroup"] == "HBB":
            for fragment in fragments:
                for site in find_pam_sites(fragment["sequence"]):
                    left, right = min(site["start"], site["pam_start"]), max(
                        site["end"], site["pam_end"]
                    )
                    if any(
                        a <= left and right <= b
                        for a, b in fragment["transcripts"][0]["cds"]
                    ):
                        guide = site["sequence"]
                        pool.add(guide)
                        origins.setdefault(guide, []).append(
                            dict(
                                reference_id=fragment["reference_id"],
                                species=locus["species"],
                                gene_id=locus["gene_id"],
                                strand=site["strand"],
                                chromosome=locus["chromosome"],
                                pam_start_0based=fragment["genomic_start_0based"]
                                + site["pam_start"],
                                pam_end_0based=fragment["genomic_start_0based"]
                                + site["pam_end"],
                            )
                        )
    # Outcome-independent ranking; the first 48 guides form the fixed full-case query batch.
    ranked = sorted(
        pool, key=lambda s: hashlib.sha256(("Ensembl116|HBB|" + s).encode()).hexdigest()
    )
    assert len(ranked) >= 48, ("Too few eligible real guides", len(ranked))
    original = parse_newick((root / "downloads/species_tree.release115.nw").read_text())
    assert set(SPECIES) <= leaf_names(original)
    tree = prune_tree(original, set(SPECIES))
    tree.length = 0
    assert leaf_names(tree) == set(SPECIES) and find_clade(tree, WANTED) is not None
    assert find_clade(tree, WANTED + ("homo_sapiens",)) is not None
    (root / "species_tree.selected.nw").write_text(to_newick(tree) + "\n")
    (root / "selected_loci.json").write_text(json.dumps(loci, indent=2) + "\n")
    (root / "cds_coordinate_checks.json").write_text(
        json.dumps(cds_checks, indent=2) + "\n"
    )
    (root / "guide_pool.json").write_text(
        json.dumps(
            dict(pool_size=len(ranked), ranked_sequences=ranked, origins=origins),
            indent=2,
        )
        + "\n"
    )
    return refs, ranked


def case_payload(refs, ranked):
    """All selected real loci and the largest predeclared guide batch."""
    options = dict(CASE)
    allowed = set(GENES[: 1 + options["background_genes"]])
    species = set(SPECIES)
    selected = [r for r in refs if r["species"] in species and r["gene"] in allowed]
    return dict(
        genes=selected,
        guides=[
            dict(guide_id=f"g{i+1}", guide_seq=s)
            for i, s in enumerate(ranked[: options["guides"]])
        ],
        settings=options,
        task=dict(
            wanted_species=list(WANTED),
            target_gene_ids_by_species={s: ["HBB"] for s in SPECIES},
        ),
        search=dict(
            max_edit_distance=3,
            max_rna_bulge_nt=1,
            max_dna_bulge_nt=1,
            max_total_bulge_nt=1,
        ),
    )


def prepare_real(root):
    """Freeze one complete real case, using cached Ensembl sequences unchanged."""
    root = Path(root)
    refs, ranked = master(root)
    source = root / "cases" / CASE_NAME / "input.json"
    write_json(source, case_payload(refs, ranked))
    case = dict(
        name=CASE_NAME,
        input=f"cases/{CASE_NAME}/input.json",
        sha256=sha256(source),
        seed=0,
        group="real",
        settings=dict(CASE),
        memberships=[dict(axis="case", value="full")],
    )
    write_json(
        root / "cases.json",
        dict(suite="real", design="single_case_study", cases=[case]),
    )
    return root / "cases.json"


SITE_TYPES = ("gap_free_possible", "bulge_required")


def site_type_counts(reference, predicted):
    """Partition reference PAM sites into disjoint, exhaustive classes.

    A gap-free-possible site has at least one valid gap-free reference alignment.
    A bulge-required site has none. A site's recovery counts any accepted hit at
    that physical PAM site, irrespective of the reported alignment category.
    """
    all_sites = {site_key(record) for record in reference}
    gap_free = {
        site_key(record) for record in reference if record["kind"] == "gap_free"
    }
    found = {site_key(record) for record in predicted}
    groups = {"gap_free_possible": gap_free, "bulge_required": all_sites - gap_free}
    return [
        dict(
            site_type=name,
            reference_sites=len(sites),
            found_sites=len(sites & found),
            missed_sites=len(sites - found),
            recall=len(sites & found) / len(sites) if sites else None,
        )
        for name, sites in groups.items()
    ]


def summarize_site_types(rows):
    summary = []
    for method in METHODS:
        for kind in SITE_TYPES:
            group = [
                row
                for row in rows
                if row["method"] == method and row["site_type"] == kind
            ]
            item = dict(method=method, site_type=kind, repeats=len(group))
            for metric in ("reference_sites", "found_sites", "missed_sites", "recall"):
                values = [row[metric] for row in group if row[metric] is not None]
                item[metric] = statistics.median(values) if values else None
                item[metric + "_min"] = min(values) if values else None
                item[metric + "_max"] = max(values) if values else None
            summary.append(item)
    return summary


def plot_tables(runs):
    """Recover plot medians and site classes from the single per-repeat CSV."""
    metrics = ("total_seconds", "peak_tree_rss_sampled_mib", "site_recall", "fn_sites")
    summary = {
        method: {
            metric: statistics.median(
                float(row[metric]) for row in runs if row["method"] == method
            )
            for metric in metrics
        }
        for method in METHODS
    }
    types = [
        dict(
            method=row["method"],
            site_type=kind,
            **{
                metric: (
                    float(row[f"{kind}_{metric}"])
                    if row[f"{kind}_{metric}"] not in ("", None)
                    else None
                )
                for metric in (
                    "reference_sites",
                    "found_sites",
                    "missed_sites",
                    "recall",
                )
            },
        )
        for row in runs
        for kind in SITE_TYPES
    ]
    return summary, summarize_site_types(types)
