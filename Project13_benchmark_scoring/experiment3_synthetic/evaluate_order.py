"""Check predeclared ordinal relations, without constructing a reference score."""
from fractions import Fraction
from scipy.stats import kendalltau
from . import HERE, RESULTS
from ..common import read_json, read_tsv, write_json, write_tsv
from .benchmark import competition_ranks, verify_search
from ..common import file_hash
from .generate_data import enumerate_sites
from Project13_searching import CandidateSearcher
from Project13_scoring import GuideScorer


def compare_pairs(scores,pairs):
    rows=[]
    for pair in pairs:
        better,worse=pair['better_guide'],pair['worse_guide']
        difference=scores[better]-scores[worse]
        outcome='correct' if difference>0 else 'tie' if difference==0 else 'reversed'
        rows.append(dict(**pair,F_better=float(scores[better]),F_worse=float(scores[worse]),
            difference=float(difference),outcome=outcome))
    return rows


def main():
    data,out=HERE/'data',RESULTS
    expected=read_tsv(data/'expected_order.tsv')
    pairs=read_tsv(data/'expected_pairs.tsv')
    baseline=read_tsv(out/'baseline.tsv')
    groups={}
    for row in expected:groups.setdefault(row['comparison_group'],[]).append(row)
    families=list(dict.fromkeys(r['family'] for r in expected))
    default={r['guide_id']:Fraction(r['F_exact']) for r in baseline}
    settings=[('default','1',default)]
    sweeps={}
    for row in read_tsv(out/'global_scores.tsv'):
        sweeps.setdefault((row['parameter'],row['value']),{})[row['guide_id']]=Fraction(row['F_exact'])
    settings.extend((parameter,value,scores) for (parameter,value),scores in sweeps.items())
    pair_rows,metrics,chain_rows,default_ranks=[],[],[],[]
    for parameter,value,scores in settings:
        compared=compare_pairs(scores,pairs)
        pair_rows.extend(dict(parameter=parameter,value=value,**r) for r in compared)
        chain_results=[]
        for name,rows in groups.items():
            ids=[r['guide_id'] for r in rows]
            ranks=competition_ranks({g:scores[g] for g in ids})
            wanted=[int(r['expected_rank']) for r in rows]
            actual=[ranks[g] for g in ids]
            exact=all(a==b for a,b in zip(wanted,actual))
            tau=float(kendalltau(wanted,actual,variant='b').statistic)
            record=dict(parameter=parameter,value=value,comparison_group=name,family=rows[0]['family'],
                exact_chain=int(exact),kendall_tau_b=tau)
            chain_results.append(record)
            chain_rows.append(record)
            if parameter=='default':
                default_ranks.extend(dict(guide_id=r['guide_id'],family=r['family'],comparison_group=name,
                    expected_rank=r['expected_rank'],F_rank_within_group=ranks[r['guide_id']],
                    F=float(scores[r['guide_id']])) for r in rows)
        for family in ['all',*families]:
            selected=[r for r in compared if family=='all' or r['family']==family]
            chains=[r for r in chain_results if family=='all' or r['family']==family]
            counts={outcome:sum(r['outcome']==outcome for r in selected) for outcome in ('correct','tie','reversed')}
            metrics.append(dict(parameter=parameter,value=value,family=family,total_pairs=len(selected),
                **counts,strict_pair_agreement=counts['correct']/len(selected),
                chains=len(chains),exact_chains=sum(r['exact_chain'] for r in chains),
                mean_chain_kendall_tau_b=sum(r['kendall_tau_b'] for r in chains)/len(chains)))
    write_tsv(out/'pair_comparisons.tsv',pair_rows)
    write_tsv(out/'order_metrics.tsv',metrics)
    write_tsv(out/'chain_metrics.tsv',chain_rows)
    write_tsv(out/'within_group_ranks.tsv',default_ranks)

    # Separate frozen example from the user's screenshot: do not pretend that
    # a target-copy benefit and a risk change have an unambiguous total order.
    limitation=read_json(data/'limitation_input.json')
    searcher=CandidateSearcher(max_edit_distance=3,max_rna_bulge_nt=0,max_dna_bulge_nt=0,max_total_bulge_nt=0)
    task=limitation['task']
    searcher.build(limitation['genes'],task['wanted_species'],task['target_gene_ids_by_species'])
    searcher.candidates=limitation['guides']
    bundle=searcher.search()
    limitation_check=verify_search(bundle,enumerate_sites(limitation['guides'],limitation['genes']))
    scored=GuideScorer({'s0':1,'i0':1}).run(bundle,task)
    limitation_rows=[]
    for row in scored.guides:
        f=row.features
        limitation_rows.append(dict(guide_id=f.guide_id,C=f.C,T=f.T,S=f.S,I=f.I,
            F=row.final_score,F_exact=str(row.score_exact),rank_within_limitation=row.final_rank,
            description='clean one target/species' if f.guide_id=='g01' else 'three targets/species plus cross-species risk',
            included_in_order_accuracy=0))
    write_tsv(out/'limitation.tsv',limitation_rows)
    write_json(out/'limitation_search_bundle.json',bundle)
    write_json(out/'order_audit.json',dict(
        expected_answer='Ordinal pairwise relations within each predeclared 12-guide chain; no numeric utility',
        expected_order_sha256=file_hash(data/'expected_order.tsv'),expected_pairs_sha256=file_hash(data/'expected_pairs.tsv'),
        candidate_count=len(expected),comparison_groups=len(groups),expected_pairs=len(pairs),
        no_cross_group_total_order=True,limitation_excluded=True,limitation_search=limitation_check,
        limitation_input_sha256=file_hash(data/'limitation_input.json'),wet_lab_validation=False,
        production_defaults=dict(s0=1,i0=1)))
    for r in metrics:
        if r['parameter']=='default':print(f"{r['family']}: {r['correct']}/{r['total_pairs']} strict; ties={r['tie']}; reversed={r['reversed']}; chains={r['exact_chains']}/{r['chains']}")
    print('Limitation:',[(r['guide_id'],r['F']) for r in limitation_rows])


if __name__=='__main__':main()
