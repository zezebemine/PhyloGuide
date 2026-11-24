"""Sum site CFD within each species, average by group, and rank guides by F."""
from fractions import Fraction
from .models import GuideFeatures, GuideScore, SpeciesScore


def aggregate_numeric(guides, sites, statuses, task):
    summaries = {}
    for guide in guides:
        for species in (*task["wanted_species"], *task["unwanted_species"]):
            wanted = species in task["wanted_species"]
            status = statuses[species]
            summaries[guide.guide_id, species] = SpeciesScore(
                guide.guide_id, species, "wanted" if wanted else "unwanted",
                status["target_data_status"], status["background_status"], status["search_status"],
                False, target_sum=0.0 if wanted else None,
                scope_sum=None if wanted else 0.0, non_target_gene_sum=0.0,
                numeric_exact={key: Fraction(0) for key in "TSI"})
    for site in sites:
        if site.species_scope == "excluded":
            continue
        # Keep sums and ties exact for the decimal values produced by CFD.
        cfd = Fraction(str(site.cfd_result.cfd))
        row = summaries[site.hit.guide_id, site.hit.species_id]
        if site.is_eligible_target:
            row.numeric_exact["T"] += cfd
            row.target_site_count += 1
        if site.is_scope_site:
            row.numeric_exact["S"] += cfd
            row.target_site_count += 1
        if ((site.is_eligible_target or site.is_scope_site)
                and site.hit.mismatch_count == 0 and site.hit.bulge_count == 0):
            row.exact_target_covered = True
        if site.is_non_target_gene:
            row.numeric_exact["I"] += cfd
            row.non_target_gene_site_count += 1
    for row in summaries.values():
        if row.species_scope == "wanted":
            row.target_sum = float(row.numeric_exact["T"])
        else:
            row.scope_sum = float(row.numeric_exact["S"])
        row.non_target_gene_sum = float(row.numeric_exact["I"])
    return [summaries[key] for key in sorted(summaries)]


def build_numeric_features(guides, rows, sites, task, config):
    row_map = {(row.guide_id, row.species_id): row for row in rows}
    result = []
    for guide in guides:
        wanted = [row_map[guide.guide_id, s] for s in task["wanted_species"]]
        unwanted = [row_map[guide.guide_id, s] for s in task["unwanted_species"]]
        cw_count = sum(row.exact_target_covered for row in wanted)
        cu_count = sum(row.exact_target_covered for row in unwanted)
        cw, cu = Fraction(cw_count, len(wanted)), Fraction(cu_count, len(unwanted))
        exact = {"C": cw * (1-cu),
                 # Include every declared species, including genuine zero-hit or
                 # confirmed-absent species. Missing data was rejected upstream.
                 # This is a species mean of site sums, never a per-site mean.
                 "T": sum((r.numeric_exact["T"] for r in wanted), Fraction(0)) / len(wanted),
                 "S": sum((r.numeric_exact["S"] for r in unwanted), Fraction(0)) / len(unwanted),
                 "I": sum((r.numeric_exact["I"] for r in wanted+unwanted), Fraction(0)) / (len(wanted)+len(unwanted))}
        exon_info = []
        if config.get("report_exon_position", True):
            for site in sites:
                if site.hit.guide_id == guide.guide_id and site.is_eligible_target:
                    for a in site.hit.annotations:
                        if (a.eligible_target and a.gene_id in task["target_gene_ids_by_species"][site.hit.species_id]
                                and (a.exon_id or a.exon_rank is not None or a.relative_cds_position is not None)):
                            exon_info.append({"species_id": site.hit.species_id, "site_id": site.hit.physical_site_id,
                                "reference_id": a.reference_id, "exon_id": a.exon_id,
                                "exon_rank": a.exon_rank, "relative_cds_position": a.relative_cds_position})
        result.append(GuideFeatures(
            guide_id=guide.guide_id, guide_seq=guide.guide_seq,
            exact_covered_species=cw_count, wanted_species_count=len(wanted), exact_coverage=float(cw),
            gc_fraction=sum(b in "GC" for b in guide.guide_seq)/20,
            exon_position_summary=tuple(exon_info), unwanted_exact_covered_species=cu_count,
            unwanted_species_count=len(unwanted), unwanted_exact_coverage=float(cu),
            **{key: float(value) for key, value in exact.items()}, numeric_exact=exact))
    return result


def rank_numeric(features, config):
    s0, i0 = Fraction(str(config["s0"])), Fraction(str(config["i0"]))
    scores = []
    for feature in features:
        values = feature.numeric_exact or {key: Fraction(str(getattr(feature, key))) for key in "CTSI"}
        numerator = values["C"] * values["T"]
        denominator = (1+values["S"]/s0) * (1+values["I"]/i0)
        exact = numerator/denominator
        value = float(exact)
        reasons = (("zero_scope_adjusted_coverage",) if values["C"] == 0 else ())
        scores.append(GuideScore(feature, value, exact, reason_codes=reasons))
    # Biological ties stay tied. Sequence/ID controls display only.
    scores.sort(key=lambda score: (-score.score_exact, score.features.guide_seq, score.features.guide_id))
    previous, rank = None, 0
    for position, score in enumerate(scores, 1):
        if score.score_exact != previous:
            rank, previous = position, score.score_exact
        score.final_rank, score.display_order = rank, position
    return scores


def apply_eligibility(scores, task):
    threshold = task["minimum_exact_coverage"]
    eligible_position = 0
    eligible_rank = 0
    previous = None
    for score in scores:
        score.eligible = score.features.exact_coverage >= threshold
        if score.eligible:
            eligible_position += 1
            if score.score_exact != previous:
                eligible_rank = eligible_position
                previous = score.score_exact
            score.eligible_rank = eligible_rank
        else:
            score.reason_codes += ("below_coverage_threshold",)
    return scores
