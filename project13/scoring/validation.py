"""Convert the uniform search bundle into the records used for scoring."""
from dataclasses import replace
import json

from .models import Annotation, Guide, Hit, ReferenceInfo

DNA_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def array(value):
    """JSON cells in TSV and native lists in the Python handoff share one path."""
    return json.loads(value) if isinstance(value, str) else value


def normalize_references(rows):
    references = {}
    for row in rows:
        ref_id = row["reference_id"]
        length = int(row["sequence_length"])
        gene_id = row["gene_id"]
        annotations = (Annotation(gene_id, row.get("orthogroup_id", ""), 0, length,
                                  reference_id=ref_id),) if gene_id else ()
        references[ref_id] = ReferenceInfo(
            ref_id, row["species_id"], length, annotations,
            row["annotation_complete"], row.get("assembly_or_source", "unspecified"),
            row.get("coordinate_system", "reference_fragment"))
    return references


def validate_task(task, references, statuses):
    """Fill optional task settings; the caller supplies valid species groups."""
    task = dict(task)
    task["wanted_species"] = tuple(task["wanted_species"])
    task["unwanted_species"] = tuple(task["unwanted_species"])
    task.setdefault("target_orthogroup", "target")
    genes = dict(task.get("target_gene_ids_by_species", {}))
    for species in (*task["wanted_species"], *task["unwanted_species"]):
        genes.setdefault(species, tuple(sorted({
            a.gene_id for ref in references.values() if ref.species_id == species
            for a in ref.annotations if a.orthogroup_id == task["target_orthogroup"]})))
    task["target_gene_ids_by_species"] = genes
    task.setdefault("target_region_policy", "any_supplied_target_region")
    task.setdefault("allowed_target_regions", {})
    task.setdefault("coverage_mode", "partial")
    task.setdefault("minimum_exact_coverage", 1.0 if task["coverage_mode"] == "strict" else 0.0)
    return task


def normalize_config(config, max_bulges):
    return {
        "s0": 1, "i0": 1, "score_version": "ctsi_product_v3",
        "coverage_definition": "exact_gap_free_pam",
        "site_aggregation": "best_cfd_per_pam_then_species_mean",
        "non_target_definition": "other_genes_both_species_groups",
        "final_rank_ties": "competition",
        "bulge_model": "doench2016_single_bulge_product_v1" if max_bulges else "none",
        **config,
    }


def normalize_guides(rows):
    return {row["guide_id"]: Guide(row["guide_id"], row["guide_seq"]) for row in rows}


def normalize_hits(rows, guides, references, task):
    hits = []
    for row in rows:
        ref_id = row["reference_id"]
        ref = references[ref_id]
        start, end = int(row["start"]), int(row["end"])
        region_allowed = task["target_region_policy"] == "any_supplied_target_region" or any(
            left <= start and end <= right for left, right in task["allowed_target_regions"].get(ref_id, ()))
        target_genes = task["target_gene_ids_by_species"].get(ref.species_id, ())
        annotations = tuple(replace(
            a,
            # Explicit gene IDs define target identity when the search input
            # has no orthogroup annotation.
            orthogroup_id=task["target_orthogroup"] if a.gene_id in target_genes else a.orthogroup_id,
            eligible_target=region_allowed and a.start <= start and end <= a.end,
        ) for a in ref.annotations if a.start < end and start < a.end)

        bulge_type, position, base = "none", None, None
        gaps = array(row["gaps"])
        if gaps:
            gap = gaps[0]  # Upstream currently permits one 1 nt bulge.
            bulge_type = gap["type"].replace("_bulge", "")
            if bulge_type == "rna":
                position = gap["guide_start"] + 1
                base = gap["sequence"].replace("T", "U")
            else:
                position = gap["target_start"] + 1
                base = DNA_COMPLEMENT[gap["sequence"]]
        differences = tuple(array(row["mismatch_details"]))
        hits.append(Hit(
            guide_id=row["guide_id"], reference_id=ref_id, species_id=ref.species_id,
            start=start, end=end, strand=row["strand"], target_seq=row["target_seq"], pam=row["pam"],
            mismatch_count=len(differences),
            mismatch_positions=tuple(m["guide_position"] for m in differences),
            physical_site_id=row["physical_site_id"], annotations=annotations,
            source_reference_ids=(ref_id,), bulge_type=bulge_type, bulge_position=position,
            bulge_base=base, guide_alignment=row["guide_alignment"],
            target_alignment=row["target_alignment"], mismatch_details=differences,
            alignment_id=row["alignment_id"], transcript_annotations=tuple(array(row["annotations"]))))
    return hits


def normalize_inputs(guides, hits, references, search_meta, task, config):
    meta = dict(search_meta)
    references = normalize_references(references)
    statuses = {row["species_id"]: dict(row) for row in meta["species_status"]}
    task = validate_task(task, references, statuses)
    config = normalize_config(config, meta["max_bulges"])
    guides = normalize_guides(guides)
    hits = normalize_hits(hits, guides, references, task)
    return list(guides.values()), hits, references, meta, statuses, task, config
