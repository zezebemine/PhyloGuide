"""Read the search handoff and write the scoring tables."""
import csv
import json
from pathlib import Path


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def read_tsv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_search_bundle(path):
    """Accept bundle.json, a directory containing it, or the four search files."""
    root = Path(path)
    if root.is_file():
        return read_json(root)
    if (root / "bundle.json").exists():
        return read_json(root / "bundle.json")
    return {
        "guides": read_tsv(root / "guides.tsv"),
        "hits": read_tsv(root / "hits.tsv"),
        "references": read_tsv(root / "references.tsv"),
        "search_meta": read_json(root / "search_meta.json"),
    }


def load_scoring_config(path):
    config = read_json(path)
    for name in ("cfd_manifest", "bulge_manifest"):
        if name in config:
            config[name] = str((Path(path).parent / config[name]).resolve())
    return config


def _cell(value):
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, (tuple, list, dict)):
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    return value


def write_tsv(path, rows, fields):
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({name: _cell(row[name]) for name in fields} for row in rows)


def site_rows(result):
    """Keep every alternative, its CFD and whether it won for this PAM site."""
    rows = []
    for site in result.alignments:
        hit, score = site.hit, site.cfd_result
        rows.append({
            "guide_id": hit.guide_id, "alignment_id": hit.alignment_id,
            "physical_site_id": hit.physical_site_id, "reference_id": hit.reference_id,
            "species_id": hit.species_id, "start": hit.start, "end": hit.end,
            "strand": hit.strand, "target_seq": hit.target_seq, "pam": hit.pam,
            "guide_alignment": hit.guide_alignment, "target_alignment": hit.target_alignment,
            "mismatch_count": hit.mismatch_count, "mismatch_positions": hit.mismatch_positions,
            "bulge_type": hit.bulge_type, "bulge_position": hit.bulge_position,
            "bulge_base": hit.bulge_base, "pam_factor": score.pam_factor,
            "mismatch_details": score.mismatch_details, "bulge_factor": score.bulge_factor,
            "bulge_details": score.bulge_details, "cfd": score.cfd,
            "cfd_status": "ok" if score.cfd is not None else "unsupported_bulge",
            "score_model": score.score_model, "selected_alignment": site.selected_alignment,
            "species_scope": site.species_scope,
            "selected_for_T": site.selected_for_target,
            "selected_for_S": site.selected_for_scope,
            "selected_for_I": site.selected_for_non_target_gene,
            "transcript_annotations": hit.transcript_annotations,
        })
    return rows


def species_rows(result):
    return [{
        "guide_id": row.guide_id, "species_id": row.species_id,
        "species_scope": row.species_scope, "exact_target_covered": row.exact_target_covered,
        "target_site_count": row.target_site_count, "target_sum": row.target_sum,
        "scope_sum": row.scope_sum, "non_target_gene_sum": row.non_target_gene_sum,
        "non_target_gene_site_count": row.non_target_gene_site_count,
    } for row in result.species_scores]


def guide_rows(result):
    config = result.run["scoring_config"]
    incomplete = set(result.run["unsupported_guide_ids"])
    return [{
        "guide_id": row.features.guide_id, "guide_seq": row.features.guide_seq,
        "wanted_coverage": row.features.exact_coverage,
        "unwanted_coverage": row.features.unwanted_exact_coverage,
        **{name: getattr(row.features, name) for name in "CTSI"},
        "s0": config["s0"], "i0": config["i0"],
        "F": row.final_score, "rank": row.final_rank,
        "eligible": row.eligible, "eligible_rank": row.eligible_rank,
        "ranking_status": ("partial_cfd" if row.features.guide_id in incomplete else "complete"),
    } for row in result.guides]


SITE_FIELDS = ("guide_id", "alignment_id", "physical_site_id", "reference_id", "species_id",
    "start", "end", "strand", "target_seq", "pam", "guide_alignment", "target_alignment",
    "mismatch_count", "mismatch_positions", "bulge_type", "bulge_position", "bulge_base",
    "pam_factor", "mismatch_details", "bulge_factor", "bulge_details", "cfd", "cfd_status",
    "score_model", "selected_alignment", "species_scope", "selected_for_T", "selected_for_S",
    "selected_for_I", "transcript_annotations")
SPECIES_FIELDS = ("guide_id", "species_id", "species_scope", "exact_target_covered",
    "target_site_count", "target_sum", "scope_sum", "non_target_gene_sum", "non_target_gene_site_count")
GUIDE_FIELDS = ("guide_id", "guide_seq", "wanted_coverage", "unwanted_coverage", "C", "T", "S", "I",
    "s0", "i0", "F", "rank", "eligible", "eligible_rank", "ranking_status")


def write_results(result, output_dir):
    root = Path(output_dir)
    root.mkdir(parents=True, exist_ok=True)
    rows = site_rows(result)
    write_tsv(root / "scored_hits.tsv", [row for row in rows if row["cfd"] is not None], SITE_FIELDS)
    write_tsv(root / "skipped_hits.tsv", [
        {name: "" if value is None else value for name, value in row.items()}
        for row in rows if row["cfd"] is None
    ], SITE_FIELDS)
    write_tsv(root / "species_scores.tsv", species_rows(result), SPECIES_FIELDS)
    write_tsv(root / "ranked_guides.tsv", guide_rows(result), GUIDE_FIELDS)
    (root / "scoring_run.json").write_text(
        json.dumps(result.run, ensure_ascii=False, indent=2), encoding="utf-8")
