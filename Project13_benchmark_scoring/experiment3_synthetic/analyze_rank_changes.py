"""Explain large movements in the EXISTING global sweeps; no guide-only runs."""
from collections import Counter
from fractions import Fraction

from . import HERE, RESULTS
from ..common import read_tsv, write_json, write_tsv
from ..common import file_hash

LARGE_CHANGE = 10  # Descriptive cutoff in a 96-guide list, not a p-value.
CASE_IDS = ['g048', 'g040', 'g060', 'g052', 'g073', 'g030', 'g096', 'g072']


def relation(other, guide):
    return 'ahead' if other > guide else 'behind' if other < guide else 'tied'


def movement_counts(old, new, guide):
    counts = Counter()
    for other in old:
        if other == guide:
            continue
        before, after = relation(old[other], old[guide]), relation(new[other], new[guide])
        if before == 'ahead' and after != 'ahead':
            counts['removed_ahead'] += 1
        if before != 'ahead' and after == 'ahead':
            counts['added_ahead'] += 1
        if before == 'tied' and after != 'tied':
            counts['baseline_ties_broken'] += 1
    return {key: counts[key] for key in ('removed_ahead', 'added_ahead', 'baseline_ties_broken')}


def main():
    data, out = HERE / 'data', RESULTS
    sources = [data/'candidates.tsv', out/'baseline.tsv', out/'global_scores.tsv', out/'site_cfd.tsv']
    frozen = {p.relative_to(HERE.parents[1]).as_posix(): file_hash(p) for p in sources}
    candidates = {r['guide_id']:r for r in read_tsv(sources[0])}
    baseline = {r['guide_id']:r for r in read_tsv(sources[1])}
    sites = read_tsv(sources[3])
    old = {g:Fraction(r['F_exact']) for g,r in baseline.items()}
    settings = {}
    for row in read_tsv(sources[2]):
        settings.setdefault((row['parameter'], row['value']), {})[row['guide_id']] = row
    details = []
    for (parameter, value), rows in settings.items():
        scores = {g:Fraction(r['F_exact']) for g,r in rows.items()}
        for guide, row in rows.items():
            base, meta = baseline[guide], candidates[guide]
            counts = movement_counts(old, scores, guide)
            gain = int(base['rank']) - int(row['rank'])
            assert gain == counts['removed_ahead'] - counts['added_ahead']
            relevant = Fraction(base['S' if parameter == 's0' else 'I'])
            selected = [s for s in sites if s['guide_id'] == guide]
            role_counts = Counter(s['role'] for s in selected)
            endpoint = float(value) in (.1, 10)
            mechanism = ('direct_penalty_response' if scores[guide] != old[guide]
                         else 'competition_only' if gain else 'unchanged')
            details.append(dict(parameter=parameter, value=value, guide_id=guide,
                family=meta['family'], level=meta['level'], condition=meta['condition'],
                baseline_rank=int(base['rank']), new_rank=int(row['rank']), rank_gain=gain,
                large_change=int(abs(gain) >= LARGE_CHANGE), endpoint=int(endpoint),
                baseline_F=float(old[guide]), new_F=float(scores[guide]),
                fold_F=float(scores[guide]/old[guide]) if old[guide] else '',
                **{k:base[k] for k in ('C','T','S','I','Cw','Cu')},
                T_sites=role_counts['T'], S_sites=role_counts['S'], I_sites=role_counts['I'],
                affected_S_species=len({s['species'] for s in selected if s['role']=='S'}),
                affected_I_species=len({s['species'] for s in selected if s['role']=='I'}),
                risk_mismatch_counts=','.join(map(str, sorted({int(s['mismatches']) for s in selected if s['role'] in ('S','I')}))),
                risk_CFD_values=','.join(sorted({s['CFD'] for s in selected if s['role'] in ('S','I')})),
                elasticity_at_default=float(relevant/(1+relevant)) if old[guide] else '',
                mechanism=mechanism, **counts))
    write_tsv(out/'rank_change_details.tsv', details)
    large = [r for r in details if r['endpoint'] and r['large_change']]
    large.sort(key=lambda r:(r['parameter'],float(r['value']),-abs(r['rank_gain']),r['guide_id']))
    write_tsv(out/'large_rank_changes.tsv', large)
    summaries = []
    for (parameter,value) in settings:
        selected = [r for r in details if r['parameter']==parameter and r['value']==value]
        summaries.append(dict(parameter=parameter,value=value,cutoff_abs_rank_change=LARGE_CHANGE,
            large_guides=sum(r['large_change'] for r in selected),
            large_design_profiles=len({(r['family'],r['level']) for r in selected if r['large_change']}),
            direct_large=sum(r['large_change'] and r['mechanism']=='direct_penalty_response' for r in selected),
            competition_only_large=sum(r['large_change'] and r['mechanism']=='competition_only' for r in selected),
            max_gain=max(r['rank_gain'] for r in selected),max_loss=-min(r['rank_gain'] for r in selected)))
    write_tsv(out/'rank_change_summary.tsv',summaries)
    cases = [r for r in details if r['guide_id'] in CASE_IDS]
    write_tsv(out/'rank_change_cases.tsv',cases)

    # Every changed pairwise relation for the selected endpoint examples.
    # This shows actual rivals, rather than inferring causes from rank alone.
    crossings = []
    for case in cases:
        if not case['endpoint']:
            continue
        parameter,value,guide=case['parameter'],case['value'],case['guide_id']
        current={g:Fraction(r['F_exact']) for g,r in settings[parameter,value].items()}
        grouped = {}
        for other in baseline:
            if guide==other:
                continue
            before,after=relation(old[other],old[guide]),relation(current[other],current[guide])
            if before==after:
                continue
            key=(candidates[other]['family'],candidates[other]['level'],before,after)
            grouped.setdefault(key,[]).append(other)
        for (family,level,before,after),other_ids in grouped.items():
            example=sorted(other_ids)[0]
            crossings.append(dict(parameter=parameter,value=value,guide_id=guide,
                other_family=family,other_level=level,other_guide_ids=','.join(sorted(other_ids)),
                other_count=len(other_ids),baseline_relation_of_other=before,new_relation_of_other=after,
                other_baseline_F=float(old[example]),other_new_F=float(current[example]),
                contributes_to_rank_gain=int(before=='ahead' and after!='ahead')*len(other_ids)
                    -int(before!='ahead' and after=='ahead')*len(other_ids)))
    write_tsv(out/'rank_change_crossings.tsv',crossings)
    assert frozen == {p.relative_to(HERE.parents[1]).as_posix():file_hash(p) for p in sources}
    write_json(out/'rank_change_audit.json', dict(
        frozen_source_sha256=frozen,global_sweeps_only=True,no_single_guide_perturbations=True,
        large_change_rule='abs(default competition rank - new competition rank) >= 10',
        cutoff_interpretation='Descriptive display threshold only; not statistical significance',
        endpoint_values=[.1,10],full_grid_retained=True,
        automatic_selection='All endpoint movements meeting cutoff, not selected for favorable direction',
        representative_policy='All 96 guides have distinct within-family levels; fixed illustrative cases represent high/lower S/I burden, coverage-only and similarity cases, not independent biological replicates',
        case_guide_ids=CASE_IDS,biological_interpretation='Simulated locus patterns and model preferences, not measured change in cleavage or safety'))
    for row in summaries:
        if float(row['value']) in (.1,10):
            print(row)


if __name__=='__main__':
    main()
