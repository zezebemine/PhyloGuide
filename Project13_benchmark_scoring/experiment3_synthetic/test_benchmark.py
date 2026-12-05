"""Scientific checks for sequence-derived ordinal controls and limitations."""
import unittest
from collections import Counter
from fractions import Fraction
from itertools import combinations
from . import HERE, RESULTS
from ..common import read_json, read_tsv
from .generate_data import enumerate_sites
from .benchmark import verify_search
from ..common import file_hash
from .evaluate_order import compare_pairs


class ClearOrderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,cls.out=HERE/'data',RESULTS
        cls.candidates=read_tsv(cls.data/'candidates.tsv')
        cls.sites=read_tsv(cls.data/'oracle_sites.tsv')
        cls.base={r['guide_id']:r for r in read_tsv(cls.out/'baseline.tsv')}

    def test_real_search_matches_independent_sequence_enumeration(self):
        fixed=read_json(self.data/'search_input.json')
        sites=enumerate_sites(fixed['guides'],fixed['genes'])
        self.assertEqual(len(sites),4044)
        self.assertEqual([{k:str(v) for k,v in r.items()} for r in sites],self.sites)
        verify_search(read_json(self.out/'search_bundle.json'),sites)

    def test_expected_order_uses_only_predeclared_sequence_changes(self):
        groups={}
        for row in self.candidates:groups.setdefault(row['comparison_group'],[]).append(row)
        actual_pairs=[]
        for name,rows in groups.items():
            rows.sort(key=lambda r:int(r['level']))
            family=rows[0]['family']
            self.assertEqual([int(r['level']) for r in rows],list(range(12)))
            for row in rows:
                level=int(row['level'])
                sites=[s for s in self.sites if s['guide_id']==row['guide_id']]
                counts=Counter((s['role'],int(s['mismatches'])) for s in sites)
                if family=='target_precision':self.assertEqual(counts,Counter({('T',0):12-level,('T',1):level}))
                elif family=='target_supplement':self.assertEqual(counts,Counter({('T',0):24-level,('T',1):level}))
                elif family=='wanted_coverage':self.assertEqual(counts,Counter({('T',0):12-level}))
                elif family in ('S_count','I_count'):
                    role,n=('S',4) if family=='S_count' else ('I',16)
                    self.assertEqual(counts,Counter([('T',0)]*12+[(role,1)]*(n*level)))
                elif family in ('S_similarity','I_similarity'):
                    role,n=('S',4) if family=='S_similarity' else ('I',16)
                    risk=[s for s in sites if s['role']==role]
                    mismatches=[int(s['mismatches']) for s in risk]
                    self.assertEqual(len(risk),n)
                    self.assertEqual(len({s['species'] for s in risk}),n)
                    self.assertEqual(sum(3-m for m in mismatches),(level if level<11 else 12)*n//4)
                    self.assertLessEqual(max(mismatches)-min(mismatches),1)
                    self.assertEqual(counts['T',0],12)
                else:self.assertEqual(counts,Counter([('T',0)]*(12-level)+[('S',1)]*(4*level)+[('I',1)]*(16*level)))
            actual_pairs.extend((name,a['guide_id'],b['guide_id']) for a,b in combinations(rows,2))
        saved=read_tsv(self.data/'expected_pairs.tsv')
        self.assertEqual(actual_pairs,[(r['comparison_group'],r['better_guide'],r['worse_guide']) for r in saved])
        self.assertEqual(len(groups),8)
        self.assertEqual(len(actual_pairs),528)
        task=read_json(self.data/'task.json')
        self.assertEqual((len(task['wanted_species']),len(task['unwanted_species'])),(12,4))

    def test_nested_substitutions_are_same_position_and_type(self):
        guides={r['guide_id']:r['guide_seq'] for r in self.candidates}
        for row in self.sites:
            sequence=guides[row['guide_id']]
            self.assertTrue(sequence.endswith('AAA'))
            positions=[i+1 for i,(a,b) in enumerate(zip(sequence,row['target_seq'])) if a!=b]
            self.assertEqual(positions,[18,19,20][:int(row['mismatches'])])
            self.assertTrue(all(sequence[p-1]=='A' and row['target_seq'][p-1]=='T' for p in positions))

    def test_pair_evaluator_counts_ties_and_reversals(self):
        pairs=[dict(comparison_group='x',family='x',better_guide='a',worse_guide='b',reason='fixed')]
        for values,outcome in [({'a':2,'b':1},'correct'),({'a':1,'b':1},'tie'),({'a':0,'b':1},'reversed')]:
            self.assertEqual(compare_pairs(values,pairs)[0]['outcome'],outcome)

    def test_order_metrics_match_exact_pair_counts(self):
        pairs=read_tsv(self.data/'expected_pairs.tsv')
        scores={g:Fraction(r['F_exact']) for g,r in self.base.items()}
        outcomes=compare_pairs(scores,pairs)
        metric=next(r for r in read_tsv(self.out/'order_metrics.tsv') if r['parameter']=='default' and r['family']=='all')
        for outcome in ('correct','tie','reversed'):
            self.assertEqual(int(metric[outcome]),sum(r['outcome']==outcome for r in outcomes))
        ranks=read_tsv(self.out/'within_group_ranks.tsv')
        self.assertEqual(len(ranks),96)
        self.assertTrue(all(r['expected_rank']==r['F_rank_within_group'] for r in ranks))
        self.assertEqual((int(metric['total_pairs']),int(metric['exact_chains'])),(528,8))
        for family in {r['family'] for r in self.candidates}:
            values={Fraction(r['F_exact']) for r in self.base.values() if r['family']==family}
            self.assertEqual(len(values),12)
        for row in read_tsv(self.out/'order_metrics.tsv'):
            if row['family']=='all':
                self.assertEqual((int(row['correct']),int(row['tie']),int(row['reversed'])),(528,0,0))

    def test_species_sums_and_hand_calculable_anchors(self):
        sites=read_tsv(self.out/'site_cfd.tsv')
        for g,base in self.base.items():
            for role,denominator in [('T',12),('S',4),('I',16)]:
                total=sum((Fraction(r['CFD']) for r in sites if r['guide_id']==g and r['role']==role),Fraction(0))
                self.assertAlmostEqual(float(total/denominator),float(base[role]),places=14)
        for g,C,T,F in [('g001',1,1,1),('g012',Fraction(1,12),Fraction(13,24),Fraction(13,288)),
                       ('g013',1,2,2),('g024',1,Fraction(37,24),Fraction(37,24)),
                       ('g026',Fraction(11,12),Fraction(11,12),Fraction(121,144)),
                       ('g036',Fraction(1,12),Fraction(1,12),Fraction(1,144)),
                       ('g048',1,1,Fraction(2,13)),('g060',1,1,Fraction(2,13)),
                       ('g072',0,1,0),('g084',1,1,Fraction(1,2)),
                       ('g096',Fraction(1,12),Fraction(1,12),Fraction(1,6084))]:
            for key,value in [('C',C),('T',T),('F',F)]:
                self.assertAlmostEqual(float(self.base[g][key]),float(value),places=14)

    def test_default_settings_match_and_sweeps_only_change_formula(self):
        for row in read_tsv(self.out/'global_scores.tsv'):
            base=self.base[row['guide_id']]
            if float(row['value'])==1:
                self.assertEqual(row['F'],base['F'])
                self.assertEqual(row['rank'],base['rank'])
        for row in read_tsv(self.out/'global_scores.tsv'):
            base=self.base[row['guide_id']]
            C,T,S,I=[Fraction(base[k]) for k in 'CTSI']
            s0,i0=(Fraction(row['value']),Fraction(1)) if row['parameter']=='s0' else (Fraction(1),Fraction(row['value']))
            self.assertAlmostEqual(float(C*T/((1+S/s0)*(1+I/i0))),float(row['F']),places=14)

    def test_limitation_reproduces_screenshot_and_is_excluded(self):
        rows={r['guide_id']:r for r in read_tsv(self.out/'limitation.tsv')}
        self.assertEqual(float(rows['g01']['F']),1)
        self.assertAlmostEqual(float(rows['g44']['F']),2.171865524337362,places=14)
        self.assertTrue(all(r['included_in_order_accuracy']=='0' for r in rows.values()))
        self.assertTrue(set(rows).isdisjoint(self.base))
        audit=read_json(self.out/'order_audit.json')
        self.assertTrue(audit['limitation_excluded'])
        self.assertTrue(audit['no_cross_group_total_order'])

    def test_frozen_input_hashes_and_production_files(self):
        from ..common import ROOT
        audit=read_json(self.out/'audit.json')
        for name,value in audit['input_sha256'].items():self.assertEqual(file_hash(self.data/name),value)
        for name,value in audit['source_sha256'].items():self.assertEqual(file_hash(ROOT/name),value)
        self.assertEqual(audit['candidate_count'],96)

    def test_rank_movement_accounting_matches_exact_competitors(self):
        from .analyze_rank_changes import movement_counts
        old={g:Fraction(r['F_exact']) for g,r in self.base.items()}
        settings={}
        for r in read_tsv(self.out/'global_scores.tsv'):
            settings.setdefault((r['parameter'],r['value']),{})[r['guide_id']]=Fraction(r['F_exact'])
        for r in read_tsv(self.out/'rank_change_details.tsv'):
            counts=movement_counts(old,settings[r['parameter'],r['value']],r['guide_id'])
            for key,value in counts.items():self.assertEqual(value,int(r[key]))
            self.assertEqual(int(r['rank_gain']),counts['removed_ahead']-counts['added_ahead'])
            if r['mechanism']=='competition_only':
                self.assertEqual(settings[r['parameter'],r['value']][r['guide_id']],old[r['guide_id']])

    def test_large_movement_selection_and_biological_inventory(self):
        rows=read_tsv(self.out/'rank_change_details.tsv')
        saved=read_tsv(self.out/'large_rank_changes.tsv')
        keys=lambda selected:{(r['parameter'],r['value'],r['guide_id']) for r in selected}
        expected=[r for r in rows if float(r['value']) in (.1,10) and abs(int(r['rank_gain']))>=10]
        self.assertEqual(keys(saved),keys(expected))
        g048=next(r for r in rows if r['guide_id']=='g048' and r['parameter']=='s0' and r['value']=='10')
        self.assertEqual((g048['S_sites'],g048['affected_S_species'],g048['S']),('44','4','5.5'))
        g060=next(r for r in rows if r['guide_id']=='g060' and r['parameter']=='i0' and r['value']=='10')
        self.assertEqual((g060['I_sites'],g060['affected_I_species'],g060['I']),('176','16','5.5'))
        g073=next(r for r in rows if r['guide_id']=='g073' and r['parameter']=='s0' and r['value']=='10')
        self.assertEqual(g073['mechanism'],'competition_only')
        self.assertEqual(g073['baseline_F'],g073['new_F'])
        self.assertLess(int(g073['rank_gain']),0)
        for r in read_tsv(self.out/'rank_change_cases.tsv'):
            matched=[c for c in read_tsv(self.out/'rank_change_crossings.tsv')
                     if c['guide_id']==r['guide_id'] and c['parameter']==r['parameter'] and c['value']==r['value']]
            if float(r['value']) in (.1,10):
                self.assertEqual(sum(int(c['contributes_to_rank_gain']) for c in matched),int(r['rank_gain']))

    def test_rank_analysis_does_not_change_inputs_or_scores(self):
        audit=read_json(self.out/'rank_change_audit.json')
        for name,value in audit['frozen_source_sha256'].items():self.assertEqual(file_hash(HERE.parents[1]/name),value)
        self.assertTrue(audit['global_sweeps_only'])
        self.assertTrue(audit['no_single_guide_perturbations'])


if __name__=='__main__':unittest.main()
