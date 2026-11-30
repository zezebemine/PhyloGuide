"""Format candidate-search results for downstream scoring."""


def format_reference(gene, number):
    """Convert one input reference to the scoring reference fields."""
    return {
        "reference_id": gene.get("reference_id", f"ref_{number}"),
        "species_id": gene["species"],
        "sequence_length": len(gene["sequence"]),
        "gene_id": gene["gene"],
        "orthogroup_id": gene.get("orthogroup_id", ""),
        "assembly_or_source": gene.get(
            "assembly_or_source", "unspecified"
        ),
        "coordinate_system": gene.get(
            "coordinate_system", "reference_fragment"
        ),
        "annotation_complete": gene.get(
            "annotation_complete", bool(gene.get("transcripts"))
        ),
    }


def format_references(genes):
    """Convert input references to the scoring reference fields."""
    references = []
    seen_ids = set()
    for number, gene in enumerate(genes, 1):
        reference = format_reference(gene, number)
        reference_id = reference["reference_id"]
        if reference_id in seen_ids:
            raise ValueError("reference_id should be unique.")
        seen_ids.add(reference_id)
        references.append(reference)
    return references


def flatten_hits(site_hits):
    """Emit every alternative; shared physical_site_id identifies one PAM."""
    hits = []
    for site in site_hits:
        for number, alignment in enumerate(site["alignments"], 1):
            mismatches = alignment["mismatch_details"]
            hits.append({
                "guide_id": site["guide_id"],
                "alignment_id": f"{site['guide_id']}:{site['site_id']}:a{number}",
                "reference_id": site["reference_id"],
                "start": alignment["start"], "end": alignment["end"],
                "strand": site["strand"], "target_seq": alignment["target_seq"],
                "pam": site["pam"],
                "mismatch_count": alignment["mismatch_count"],
                "mismatch_positions": [m["guide_position"] for m in mismatches],
                "mismatch_types": [m["substitution"] for m in mismatches],
                "mismatch_details": mismatches,
                "physical_site_id": site["site_id"],
                "species_id": site["species"], "gene_id": site["gene"],
                "pam_start": site["pam_start"], "pam_end": site["pam_end"],
                "context_complete": site["context_complete"],
                "edit_distance": alignment["edit_distance"],
                "rna_bulge_nt": alignment["rna_bulge_nt"],
                "dna_bulge_nt": alignment["dna_bulge_nt"],
                "gaps": alignment["gaps"],
                "guide_alignment": alignment["guide_alignment"],
                "target_alignment": alignment["target_alignment"],
                "annotations": alignment["annotations"],
            })
    return hits


def format_search_meta(references, search_parameters, use_seed_filter):
    """Describe the search parameters without hiding bulge support."""
    references_by_species = {}
    for reference in references:
        references_by_species.setdefault(reference["species_id"], []).append(
            reference["reference_id"]
        )

    species_status = []
    for species_id, reference_ids in sorted(references_by_species.items()):
        species_status.append(
            {
                "species_id": species_id,
                "target_data_status": "available",
                "background_status": "provided_regions_only",
                "background_reference_ids": sorted(reference_ids),
                "search_status": "complete",
                "annotation_status": "adequate",
            }
        )

    return {
        "schema_version": "1.2",
        "nuclease": "SpCas9",
        "spacer_length": 20,
        "pam_rule": "NGG",
        "max_mismatches": search_parameters["max_edit_distance"],
        **search_parameters,
        "distance_model": "edit_distance_with_bulges",
        "max_bulges": search_parameters["max_total_bulge_nt"],
        "allow_indels": search_parameters["max_total_bulge_nt"] > 0,
        "alignment_selection": "all_within_search_limits",
        "both_strands": True,
        "coordinate_convention": "0-based-half-open",
        "mismatch_position_convention": "1-based-guide-5prime-to-3prime",
        "search_complete": True,
        "hits_truncated": False,
        "use_seed_filter": use_seed_filter,
        "species_status": species_status,
    }
