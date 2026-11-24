"""Score alternatives, select one CFD maximum per PAM locus, then CTSI and F."""
from dataclasses import replace
from datetime import datetime, timezone

from .bulge import DEFAULT_BULGE_MANIFEST, load_bulge_tables
from .cfd import calculate_site_cfd, load_cfd_tables, DEFAULT_MANIFEST
from .classification import classify_site
from .models import ScoringResult
from .numeric import aggregate_numeric, build_numeric_features, rank_numeric, apply_eligibility
from .validation import normalize_inputs


def select_best_alignments(alignments):
    """Select the largest known CFD per PAM; retain unknowns in the evidence."""
    groups = {}
    for index, site in enumerate(alignments):
        key = (site.hit.guide_id, site.hit.species_id, site.hit.physical_site_id)
        groups.setdefault(key, []).append(index)
    selected = set()
    for key, indices in groups.items():
        known = [i for i in indices if alignments[i].cfd_result.cfd is not None]
        if not known:
            continue
        best = max(known, key=lambda i: (
            alignments[i].cfd_result.cfd,
            -alignments[i].hit.bulge_count,
            -alignments[i].hit.mismatch_count))
        selected.add(best)
    all_alignments = [replace(site, selected_alignment=i in selected)
                      for i, site in enumerate(alignments)]
    return all_alignments, [all_alignments[i] for i in sorted(selected)]


def score_guides(guides, hits, references, search_meta, target_definition, scoring_config):
    guides, hits, references, meta, statuses, task, config = normalize_inputs(
        guides, hits, references, search_meta, target_definition, scoring_config)
    tables = load_cfd_tables(config.get("cfd_manifest", DEFAULT_MANIFEST))
    bulge_tables = (load_bulge_tables(config.get("bulge_manifest", DEFAULT_BULGE_MANIFEST))
                    if meta["max_bulges"] else None)

    # Search owns all alignment work. Scoring only consumes its differences.
    alignments = [classify_site(hit, calculate_site_cfd(hit, tables, bulge_tables), task)
                  for hit in hits]
    alignments, sites = select_best_alignments(alignments)
    included_species = set(task["wanted_species"]) | set(task["unwanted_species"])
    unsupported = [site for site in alignments if site.cfd_result.cfd is None]
    incomplete = {site.hit.guide_id for site in unsupported if site.hit.species_id in included_species}
    species = aggregate_numeric(guides, sites, statuses, task)
    features = build_numeric_features(guides, species, sites, task, config)
    scores = apply_eligibility(rank_numeric(features, config), task)

    state = "success" if any(s.eligible for s in scores) else "no_eligible_candidates"
    if not guides:
        state = "no_candidates"
    elif incomplete:
        state = "partial_cfd"
    wanted_count, unwanted_count = len(task["wanted_species"]), len(task["unwanted_species"])
    run = {
        "status": state, "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "implementation_version": "1.7.0", "candidate_count": len(guides),
        "ranking_pool_size": len(scores), "unique_site_count": len(sites),
        "unique_alignment_count": len(hits), "unsupported_guide_ids": sorted(incomplete),
        "unsupported_alignment_count": len(unsupported),
        "target_definition": task, "scoring_config": config, "search_meta": meta,
        "cfd_manifest": tables.manifest,
        "excluded_species": sorted({r.species_id for r in references.values()} - included_species),
        "interpretation": "Ranking uses scoreable alignments only. Missing bulge coefficients remain unknown; affected ranks are provisional. Compatibility heuristic, not editing probability.",
        "final_score_formula": "C*T/((1+S/s0)*(1+I/i0))",
        "species_mean_denominators": {"T": wanted_count, "S": unwanted_count,
                                      "I": wanted_count + unwanted_count},
        "physical_site_aggregation": "maximum_known_cfd_per_guide_species_pam_locus",
        "bulge_manifest": bulge_tables.manifest if bulge_tables else None,
        "interaction_models": sorted({s.cfd_result.score_model for s in alignments}),
    }
    diagnostics = []
    return ScoringResult(sites, species, scores, run, diagnostics, alignments)
