"""Generate clear, controlled preference chains without a reference score."""
import random
from itertools import combinations
from . import HERE
from ..common import VALUES, write_json, write_tsv

SEED = 20261204
WANTED = [f'W{i}' for i in range(1,13)]
UNWANTED = [f'U{i}' for i in range(1,5)]
LEVELS = 12
# Twelve fixed stops on a nested path from 3 mismatches per risk site to 0.
# The final stop removes the remaining mismatches; no score is consulted.
SIMILARITY_STEPS = list(range(11)) + [12]
COMPLEMENT = str.maketrans('ACGT','TGCA')
# For every guide the last three bases are AAA. Mismatches are nested A>T
# substitutions at guide positions18,19,20, with the same NGG PAM throughout.
FAMILIES = {
    'target_precision': 'Fewer wanted species with a 1-mismatch target; same one target per species, no risk',
    'target_supplement': 'Exact primary targets fixed; fewer wanted species whose additional target has one mismatch',
    'wanted_coverage': 'More wanted species with one exact target; no risk and no copy compensation',
    'S_count': 'Fewer equal-type unwanted TARGET sites; target benefit and I fixed',
    'I_count': 'Fewer equal-type OTHER sites in all species; target benefit and S fixed',
    'S_similarity': 'More nested mismatches at unwanted TARGET risk sites; wanted targets and I fixed',
    'I_similarity': 'More nested mismatches at OTHER risk sites; wanted targets and S fixed',
    'joint_dominance': 'More exact wanted coverage AND no more S/I risk; all changes point in the same direction',
}


def risk_mismatches(level, species_count):
    removed = SIMILARITY_STEPS[level] * species_count // 4
    completed, remainder = divmod(removed, species_count)
    return [3-completed-int(i<remainder) for i in range(species_count)]


def condition_description(family, level):
    if family == 'target_precision':
        return f'{level}/12 W targets have 1 mismatch'
    if family == 'target_supplement':
        return f'{level}/12 extra targets have 1 mismatch'
    if family == 'wanted_coverage':
        return f'{12-level}/12 W species covered'
    if family == 'S_count':
        return f'{level} risk sites per U species'
    if family == 'I_count':
        return f'{level} OTHER sites per species'
    if family in ('S_similarity', 'I_similarity'):
        counts = risk_mismatches(level, 4 if family == 'S_similarity' else 16)
        return ' / '.join(f'{counts.count(mm)}x{mm}mm' for mm in (3,2,1,0) if mm in counts)
    return f'{12-level} W covered; {level} S/U; {level} I/species'


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def hamming(left,right):
    return sum(a!=b for a,b in zip(left,right))


def enumerate_sites(guides,genes):
    """Independent exhaustive NGG scan of both strands; Hamming<=3."""
    sites=[]
    for gene in genes:
        sequence=gene['sequence']
        for strand,oriented in [('+',sequence),('-',reverse_complement(sequence))]:
            for pam_start in range(20,len(oriented)-2):
                pam=oriented[pam_start:pam_start+3]
                if pam[1:]!='GG':continue
                target=oriented[pam_start-20:pam_start]
                genomic_pam=pam_start if strand=='+' else len(sequence)-pam_start-3
                for guide in guides:
                    distance=hamming(guide['guide_seq'],target)
                    if distance<=3:
                        role=('T' if gene['species'] in WANTED else 'S') if gene['gene']=='TARGET' else 'I'
                        sites.append(dict(guide_id=guide['guide_id'],reference_id=gene['reference_id'],
                            species=gene['species'],gene=gene['gene'],role=role,strand=strand,
                            pam_start=genomic_pam,target_seq=target,pam=pam,mismatches=distance))
    return sites


def main():
    rng=random.Random(SEED)
    guides,genes,planted,expected,pairs=[],[],[],[],[]
    for family in FAMILIES:
        chain=[]
        for level in range(LEVELS):
            while True:
                sequence=''.join(rng.choices('ACGT',k=17))+'AAA'
                if all(hamming(sequence,g['guide_seq'])>=9 for g in guides):break
            guide=dict(guide_id=f'g{len(guides)+1:03d}',guide_seq=sequence,family=family,
                level=level,comparison_group=family,condition=condition_description(family,level))
            guides.append(guide)
            chain.append(guide['guide_id'])
            expected.append(dict(guide_id=guide['guide_id'],comparison_group=family,
                family=family,expected_rank=level+1,condition=guide['condition'],reason=FAMILIES[family]))
        for better,worse in combinations(chain,2):
            pairs.append(dict(comparison_group=family,family=family,
                better_guide=better,worse_guide=worse,reason=FAMILIES[family]))

    def add(guide,species,gene,mm):
        bases=list(guide['guide_seq'])
        for position in [17,18,19][:mm]:bases[position]='T'
        target=''.join(bases)
        reference_id=f'ref_{len(genes)+1:04d}'
        genes.append(dict(reference_id=reference_id,species=species,gene=gene,
            sequence='ATATAT'+target+'AGG'+'TATATA',transcripts=[],annotation_complete=False,
            assembly_or_source=f'clear_order_12levels_seed{SEED}'))
        planted.append(dict(guide_id=guide['guide_id'],reference_id=reference_id,
            species=species,gene=gene,target_seq=target,pam='AGG',mismatches=mm))

    for guide in guides:
        family,level=guide['family'],guide['level']
        coverage=len(WANTED)-level if family in ('wanted_coverage','joint_dominance') else len(WANTED)
        for i,species in enumerate(WANTED[:coverage]):
            mm=int(i<level) if family=='target_precision' else 0
            add(guide,species,'TARGET',mm)
            if family=='target_supplement':add(guide,species,'TARGET',int(i<level))
        if family in ('S_count','I_count'):
            copies=level
            species_set=UNWANTED if family=='S_count' else WANTED+UNWANTED
            for species in species_set:
                for _ in range(copies):add(guide,species,'TARGET' if family=='S_count' else 'OTHER',1)
        if family in ('S_similarity','I_similarity'):
            species_set=UNWANTED if family=='S_similarity' else WANTED+UNWANTED
            for species,mm in zip(species_set,risk_mismatches(level,len(species_set))):
                add(guide,species,'TARGET' if family=='S_similarity' else 'OTHER',mm)
        if family=='joint_dominance':
            for species in UNWANTED:
                for _ in range(level):add(guide,species,'TARGET',1)
            for species in WANTED+UNWANTED:
                for _ in range(level):add(guide,species,'OTHER',1)
    sites=enumerate_sites(guides,genes)
    task=dict(wanted_species=WANTED,unwanted_species=UNWANTED,
        target_gene_ids_by_species={s:['TARGET'] for s in WANTED+UNWANTED},
        target_region_policy='any_supplied_target_region',minimum_exact_coverage=0)
    protocol=dict(version='2026-12-04_clear_order_12levels_v2',seed=SEED,candidate_count=len(guides),
        families=FAMILIES,levels_per_chain=LEVELS,comparison_groups=len(FAMILIES),
        wanted_species_count=len(WANTED),unwanted_species_count=len(UNWANTED),
        reference_fragments=len(genes),oracle_sites=len(sites),
        expected_answer='Ordinal order only within each comparison_group; no reference score or order across groups',
        comparisons_per_chain=66,total_expected_pairs=len(pairs),
        similarity_path_steps=SIMILARITY_STEPS,
        similarity_design='Remove nested mismatches in rounds across species; final stop removes the remaining mismatches. Same path is scaled to 16 OTHER-bearing species.',
        mismatch_design='Nested A>T at guide positions18,19,20; guide bases AAA; NGG gap-free',
        interpretation='Conditional sequence-design expectations, not universal wet-lab ordering by mismatch count',
        primary_metric='Strict pairwise order agreement; score ties reported separately as unresolved',
        secondary_metrics=['Kendall tau-b within each 12-guide chain','Exact full-chain agreement'],
        default=dict(s0=1,i0=1),sweep_values=VALUES,search=dict(max_edit_distance=3,max_total_bulge_nt=0),
        limitation_input='limitation_input.json; excluded from all primary expected-order metrics',
        scope='Supplied synthetic fragments only; 12 wanted and 4 unwanted; one guide per level, no biological replicates, no bulges or whole-genome accuracy',
        no_cross_group_total_order=True)
    data=HERE/'data'
    write_json(data/'protocol.json',protocol)
    write_json(data/'search_input.json',dict(genes=genes,guides=guides,task=task))
    write_json(data/'task.json',task)
    write_tsv(data/'candidates.tsv',guides)
    write_tsv(data/'planted_sites.tsv',planted)
    write_tsv(data/'oracle_sites.tsv',sites)
    write_tsv(data/'expected_order.tsv',expected)
    write_tsv(data/'expected_pairs.tsv',pairs)
    (data/'references.fasta').write_text(''.join(f">{g['reference_id']} species={g['species']} gene={g['gene']}\n{g['sequence']}\n" for g in genes),encoding='utf-8')
    print(f'Clear-order panel: {len(guides)} guides, {len(genes)} fragments, {len(sites)} enumerated hits, {len(pairs)} predeclared pairs')


if __name__=='__main__':main()
