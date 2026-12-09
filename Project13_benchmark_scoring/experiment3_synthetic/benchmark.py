"""Search fixed synthetic sequences, score once, then change only s0 / i0."""
import importlib.metadata
import platform
import subprocess

import numpy as np
from scipy.stats import spearmanr

from . import HERE, RESULTS
from ..common import ROOT, VALUES, file_hash, read_json, read_tsv, write_json, write_tsv
from Project13_searching import CandidateSearcher
from Project13_scoring import GuideScorer
from Project13_scoring.numeric import rank_numeric


def competition_ranks(scores):
    """Exact ties share rank; rank 1 + number of strictly higher scores."""
    return {guide: 1 + sum(other > value for other in scores.values())
            for guide, value in scores.items()}


def verify_search(bundle, oracle):
    expected = {(r["guide_id"], r["reference_id"], r["strand"], int(r["pam_start"]),
                 r["target_seq"], r["pam"], int(r["mismatches"])) for r in oracle}
    observed = {(r["guide_id"], r["reference_id"], r["strand"], r["pam_start"],
                 r["target_seq"], r["pam"], r["mismatch_count"]) for r in bundle["hits"]}
    # An essential scientific check: score the declared sequence evidence,
    # rather than silently changing the answer to match what search recovered.
    assert observed == expected, f"Search/oracle difference: missing={len(expected-observed)}, extra={len(observed-expected)}"
    return dict(oracle_sites=len(expected), search_sites=len(observed),
                missing_sites=0, extra_sites=0)


def main():
    data, results = HERE / "data", RESULTS
    source_files = sorted(path for path in data.iterdir() if path.is_file())
    input_hashes = {path.name: file_hash(path) for path in source_files}
    fixed = read_json(data / "search_input.json")
    candidates = {row["guide_id"]: row for row in fixed["guides"]}
    searcher = CandidateSearcher(max_edit_distance=3, max_rna_bulge_nt=0,
        max_dna_bulge_nt=0, max_total_bulge_nt=0)
    task = fixed["task"]
    searcher.build(fixed["genes"], task["wanted_species"], task["target_gene_ids_by_species"])
    # Freeze the candidate pool; build() may discover more target-derived guides.
    searcher.candidates = [{key: guide[key] for key in ("guide_id", "guide_seq")}
                           for guide in fixed["guides"]]
    bundle = searcher.search()
    search_check = verify_search(bundle, read_tsv(data / "oracle_sites.tsv"))
    write_json(results / "search_bundle.json", bundle)
    scored = GuideScorer({"s0": 1, "i0": 1}).run(bundle, task)
    assert scored.run["unsupported_alignment_count"] == 0
    baseline = {row.features.guide_id: row for row in scored.guides}
    features = [baseline[guide["guide_id"]].features for guide in fixed["guides"]]
    guide_ids = [f.guide_id for f in features]
    default_scores = {g: baseline[g].score_exact for g in guide_ids}
    rows = []
    for score in scored.guides:
        f = score.features
        row = dict(guide_id=f.guide_id, guide_seq=f.guide_seq,
            family=candidates[f.guide_id]["family"], comparison_group=candidates[f.guide_id]["comparison_group"],
            C=f.C, T=f.T, S=f.S, I=f.I, F=score.final_score, rank=score.final_rank,
            F_exact=str(score.score_exact), Cw=f.exact_coverage, Cu=f.unwanted_exact_coverage)
        rows.append(row)
    write_tsv(results / "baseline.tsv", rows)

    site_rows = []
    for site in scored.sites:
        hit = site.hit
        role = "T" if site.is_eligible_target else "S" if site.is_scope_site else "I"
        site_rows.append(dict(guide_id=hit.guide_id, reference_id=hit.reference_id,
            species=hit.species_id, role=role, strand=hit.strand, target_seq=hit.target_seq,
            pam=hit.pam, mismatches=hit.mismatch_count, CFD=site.cfd_result.cfd))
    write_tsv(results / "site_cfd.tsv", site_rows)
    write_tsv(results / "species_sums.tsv", [dict(guide_id=r.guide_id, species=r.species_id,
        scope=r.species_scope, exact_target_covered=int(r.exact_target_covered),
        T=r.target_sum, S=r.scope_sum, I=r.non_target_gene_sum) for r in scored.species_scores])

    global_rows, summary = [], []
    for parameter in ("s0", "i0"):
        for value in VALUES:
            config = dict(s0=1, i0=1)
            config[parameter] = value
            ranked = rank_numeric(features, config)
            current = {row.features.guide_id: row for row in ranked}
            gains = []
            for guide in guide_ids:
                row, old = current[guide], baseline[guide]
                gain = old.final_rank - row.final_rank
                gains.append(gain)
                global_rows.append(dict(parameter=parameter, value=value, guide_id=guide,
                    family=candidates[guide]["family"],
                    F=row.final_score, F_exact=str(row.score_exact), rank=row.final_rank,
                    delta_F=float(row.score_exact-old.score_exact),
                    rank_gain=gain, fold_F=float(row.score_exact/old.score_exact) if old.score_exact else ""))
            summary.append(dict(parameter=parameter, value=value,
                spearman_rank=float(spearmanr([baseline[g].final_rank for g in guide_ids],
                                             [current[g].final_rank for g in guide_ids]).statistic),
                mean_abs_rank_change=float(np.mean(np.abs(gains))),
                max_rank_gain=max(gains), max_rank_loss=-min(gains),
                changed_guides=sum(g != 0 for g in gains),
                score_increased=sum(current[g].score_exact > default_scores[g] for g in guide_ids),
                score_decreased=sum(current[g].score_exact < default_scores[g] for g in guide_ids)))
    write_tsv(results / "global_scores.tsv", global_rows)
    write_tsv(results / "global_summary.tsv", summary)

    assert input_hashes == {path.name: file_hash(path) for path in source_files}
    source_hashes = {}
    for module in ("Project13_scoring", "Project13_searching"):
        for path in sorted((ROOT / module).rglob("*")):
            if path.suffix in {".py", ".tsv", ".json"}:
                source_hashes[path.relative_to(ROOT).as_posix()] = file_hash(path)
    # Source ZIP submissions may not contain Git metadata.
    commit = "unknown"
    if (ROOT / ".git").exists():
        try:
            commit = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True,
                stderr=subprocess.DEVNULL,
            ).strip() or "unknown"
        except (OSError, subprocess.CalledProcessError):
            pass
    write_json(results / "audit.json", dict(production_commit=commit,
        production_version=scored.run["implementation_version"], source_sha256=source_hashes,
        python_version=platform.python_version(),
        versions={name: importlib.metadata.version(name) for name in ("numpy", "scipy", "matplotlib")},
        input_sha256=input_hashes, inputs_unchanged=True, search_check=search_check,
        candidate_count=len(guide_ids),
        default_s0=1, default_i0=1, species_denominators=dict(T=len(task['wanted_species']),
            S=len(task['unwanted_species']),I=len(task['wanted_species'])+len(task['unwanted_species'])),
        evaluation_answer="Within-group ordinal preferences; see data/expected_order.tsv and expected_pairs.tsv",
        oracle_is_wet_experiment=False, bulges_included=False,
        protocol="data/protocol.json"))
    print(f"Search verified {search_check['search_sites']} sites; scored {len(guide_ids)} candidates.")
    for row in summary:
        print(f"{row['parameter']}={row['value']:g}: mean |rank change|={row['mean_abs_rank_change']:.3f}")


if __name__ == "__main__":
    main()
