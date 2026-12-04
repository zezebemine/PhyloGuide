"""Figures for score-free expected order, parameter response and limitation."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from textwrap import fill
import numpy as np
from common import HERE,VALUES,read_tsv

FIGURES=HERE/'figures'
FAMILY_LABELS={
 'target_precision':'Wanted target precision',
 'target_supplement':'Additional wanted target',
 'wanted_coverage':'Wanted species coverage',
 'S_count':'Cross-species risk count',
 'I_count':'Other-gene risk count',
 'S_similarity':'Cross-species risk similarity',
 'I_similarity':'Other-gene risk similarity',
 'joint_dominance':'Benefit and risk improve together'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
 'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})


def save(fig,name):
    FIGURES.mkdir(exist_ok=True)
    for extension in ['png','svg','pdf']:fig.savefig(FIGURES/f'{name}.{extension}',dpi=180,bbox_inches='tight')
    plt.close(fig)


def design():
    candidates=read_tsv(HERE/'data/candidates.tsv')
    fig,axes=plt.subplots(2,4,figsize=(18,11.5),layout='constrained')
    for panel,(ax,(family,label)) in enumerate(zip(axes.flat,FAMILY_LABELS.items())):
        selected=sorted((r for r in candidates if r['family']==family),key=lambda r:int(r['level']))
        ax.axis('off')
        ax.set_title(f'{chr(65+panel)}  {label}',loc='left',fontsize=10.5,weight='bold')
        table=ax.table(cellText=[[int(r['level'])+1,r['guide_id'],fill(r['condition'],29)] for r in selected],
                       colLabels=['Level','Guide','Controlled condition'],
                       colWidths=[.12,.18,.70],cellLoc='left',bbox=[0,0,1,.95])
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        for (row,column),cell in table.get_celld().items():
            cell.set_edgecolor('#DCE3E7')
            cell.set_linewidth(.4)
            if row==0:
                cell.set_facecolor('#EAF0F4')
                cell.set_text_props(weight='bold')
    fig.suptitle('Eight scenarios with 12 distinct controlled levels each\n12 wanted species, 4 unwanted species; level 1 is preferred',fontsize=16)
    fig.supxlabel('Every level has one guide. Changes are declared before CFD/F calculation; there is no reference order between scenarios.\nIn risk patterns, nxkmm means n species with k mismatches; 0mm means exact. S/U and I/species denote site counts.',fontsize=10)
    save(fig,'01_expected_order_design')


def results_plot():
    candidates=read_tsv(HERE/'data/candidates.tsv')
    baseline={r['guide_id']:r for r in read_tsv(HERE/'results/baseline.tsv')}
    metrics=read_tsv(HERE/'results/order_metrics.tsv')
    fig,axes=plt.subplots(2,4,figsize=(17.5,9.7),layout='constrained')
    for panel,(ax,(family,label)) in enumerate(zip(axes.flat,FAMILY_LABELS.items())):
        selected=sorted((r for r in candidates if r['family']==family),
                        key=lambda r:int(r['level']))
        scores=[float(baseline[r['guide_id']]['F']) for r in selected]
        positions=list(range(1,13))
        ax.bar(positions,scores,width=.76,color='#187B91')
        if family=='joint_dominance':
            ax.set_yscale('log')
            ax.set_ylim(min(scores)*.45,max(scores)*2.2)
            ax.set_ylabel('Production F (log scale)')
        else:
            ax.set_ylim(0,max(scores)*1.2)
            ax.set_ylabel('Production F')
        for level in (0,5,11):
            value=scores[level]
            label_y=value*1.22 if family=='joint_dominance' else value+max(scores)*.035
            ax.text(level+1,label_y,f'{value:.3g}',ha='center',fontsize=8)
        ax.set_xlim(.35,12.65)
        ax.set_xticks(positions,[f"{int(r['level'])+1}: {r['guide_id']}" for r in selected],rotation=90,fontsize=7.5)
        ax.set_xlabel('Expected level: guide ID',fontsize=9)
        summary=next(r for r in metrics if r['parameter']=='default' and r['family']==family)
        ax.set_title(f'{chr(65+panel)}  {label}'+
                     f"\n12 levels; {summary['correct']}/{summary['total_pairs']} relations correct",
                     loc='left',fontsize=10.5)
        ax.grid(axis='y',alpha=.15)
    overall=next(r for r in metrics if r['parameter']=='default' and r['family']=='all')
    fig.suptitle('Expected order and F: 96 guides at 96 distinct within-scenario levels\n'+
                 f"Default s0 = i0 = 1; {overall['correct']}/{overall['total_pairs']} relations; {overall['exact_chains']}/{overall['chains']} complete chains",fontsize=15)
    fig.supxlabel('Each bar is one guide at one controlled level; levels 1 to 12 run from preferred to less preferred.\nPanel H uses a log scale. This is synthetic directional consistency, not biological prediction accuracy.',fontsize=10)
    save(fig,'02_expected_order_results')


def sensitivity():
    metrics=read_tsv(HERE/'results/order_metrics.tsv')
    movement=read_tsv(HERE/'results/global_summary.tsv')
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for col,param in enumerate(['s0','i0']):
        selected=[r for r in metrics if r['parameter']==param and r['family']=='all']
        axes[0,col].plot([float(r['value']) for r in selected],[float(r['strict_pair_agreement']) for r in selected],
            'o-',color='#197a65',label='Expected within-chain relations')
        axes[0,col].set_ylim(0,1.05)
        axes[0,col].set_ylabel('Strict pairwise agreement')
        selected=[r for r in movement if r['parameter']==param]
        axes[1,col].plot([float(r['value']) for r in selected],[float(r['mean_abs_rank_change']) for r in selected],'o-',color='#ad6645')
        axes[1,col].set_ylabel('Mean |full-list rank change| vs default')
        for row in range(2):
            ax=axes[row,col]
            ax.set_xscale('log')
            ax.set_xticks(VALUES,[str(v) for v in VALUES])
            ax.axvline(1,ls='--',color='gray')
            ax.set_xlabel(f'{param}; other parameter fixed at 1')
            ax.grid(alpha=.15)
    fig.suptitle('Global parameter sweeps | Expected chains stay ordered; full-list ranks can move',fontsize=15)
    fig.supxlabel('Cross-family movement is sensitivity only: no reference order was assigned between families.',fontsize=10)
    save(fig,'03_parameter_sensitivity')


def limitation():
    rows={r['guide_id']:r for r in read_tsv(HERE/'results/limitation.tsv')}
    fig,axes=plt.subplots(1,2,figsize=(13.5,6),gridspec_kw={'width_ratios':[1.6,1]},layout='constrained')
    ax=axes[0]
    ax.axis('off')
    ax.set(xlim=(0,1),ylim=(0,1))
    for y,guide,color,heading in [(.73,'g01','#197a65','Full coverage; one exact target / wanted species; no risk'),
                                (.35,'g44','#b76542','Full coverage; THREE exact targets / species; S risk')]:
        r=rows[guide]
        ax.text(.01,y+.12,f'{guide}: {heading}',fontsize=11,weight='bold',color=color)
        ax.text(.02,y+.02,'Wanted:  '+('●  '*4 if guide=='g01' else '●●●   '*4),fontsize=17,color=color)
        ax.text(.02,y-.07,'Unwanted TARGET risk: '+('none' if guide=='g01' else 'one 1-mismatch site in each U species'),fontsize=10)
        ax.text(.02,y-.15,f"C={float(r['C']):g}, T={float(r['T']):g}, S={float(r['S']):.6f}, I=0",fontsize=12)
    scores=[float(rows[g]['F']) for g in ['g01','g44']]
    axes[1].bar(['g01: clean','g44: extra targets + risk'],scores,color=['#197a65','#b76542'],width=.6)
    for i,value in enumerate(scores):axes[1].text(i,value+.06,f'F={value:.6f}',ha='center',fontsize=12)
    axes[1].set_ylim(0,2.6)
    axes[1].set_ylabel('Production F at s0=i0=1')
    axes[1].grid(axis='y',alpha=.15)
    fig.suptitle('Limitation | Target-copy gain can outweigh cross-species risk',fontsize=16)
    fig.supxlabel('Excluded from order-agreement metrics: benefit and risk both increase, so no unambiguous reference order is assigned.\nIf zero risk is a hard requirement, F alone does not enforce it.',fontsize=10)
    save(fig,'04_limitation_tradeoff')


def large_movements():
    rows=read_tsv(HERE/'results/large_rank_changes.tsv')
    fig,axes=plt.subplots(2,2,figsize=(17,20),layout='constrained')
    for row_index,param in enumerate(['s0','i0']):
        for col,value in enumerate([.1,10]):
            selected=[r for r in rows if r['parameter']==param and float(r['value'])==value]
            selected.sort(key=lambda r:int(r['rank_gain']))
            y=np.arange(len(selected))
            colors=['#197a65' if r['mechanism']=='direct_penalty_response' else '#b36c40' for r in selected]
            ax=axes[row_index,col]
            ax.barh(y,[int(r['rank_gain']) for r in selected],color=colors,height=.65)
            labels=[f"{r['guide_id']} {r['family']} L{int(r['level'])+1}" for r in selected]
            ax.set_yticks(y,labels,fontsize=7)
            ax.axvline(0,color='#444444',lw=1)
            ax.set_xlim(-32,32)
            for index,r in enumerate(selected):
                gain=int(r['rank_gain'])
                ax.text(gain+(.7 if gain>0 else -.7),index,f'{gain:+d}',ha='left' if gain>0 else 'right',va='center',fontsize=9)
            ax.set_xlabel('Rank gain = default rank - new rank; positive = earlier')
            ax.set_title(f'All guides use {param}={value:g}; other parameter=1',loc='left',fontsize=11)
            ax.grid(axis='x',alpha=.15)
    fig.legend(handles=[Patch(color='#197a65',label='Own F changes: direct penalty response'),
                        Patch(color='#b36c40',label='Own F fixed: competition only')],loc='outside lower center',ncol=2)
    fig.suptitle('All endpoint movements with |rank change| >= 10\nAll 96 distinct scenario levels analyzed; descriptive cutoff, no significance test',fontsize=14)
    save(fig,'05_large_rank_changes')


def movement_mechanisms():
    rows=read_tsv(HERE/'results/rank_change_cases.tsv')
    selected_ids={'s0':['g048','g040','g073','g030'],'i0':['g060','g052','g040','g030']}
    baseline={r['guide_id']:r for r in read_tsv(HERE/'results/baseline.tsv')}
    names={guide:f"S={float(baseline[guide]['S']):.3g}, I={float(baseline[guide]['I']):.3g}"
           for guide in set(selected_ids['s0']+selected_ids['i0'])}
    names['g030']='7/12 wanted coverage; no risk'
    colors=plt.get_cmap('tab10').colors
    fig,axes=plt.subplots(2,2,figsize=(14,10),layout='constrained')
    for col,param in enumerate(['s0','i0']):
        for index,guide in enumerate(selected_ids[param]):
            selected=[r for r in rows if r['guide_id']==guide and r['parameter']==param]
            selected.sort(key=lambda r:float(r['value']))
            for row,key in enumerate(['new_F','new_rank']):
                axes[row,col].plot([float(r['value']) for r in selected],[float(r[key]) for r in selected],
                    'o-',ms=4,color=colors[index],label=f"{guide}: {names[guide]}")
        for row in range(2):
            ax=axes[row,col]
            ax.set_xscale('log')
            ax.set_xticks(VALUES,[str(v) for v in VALUES])
            ax.axvline(1,ls='--',color='gray')
            ax.set_xlabel(f'{param} for ALL96 guides; other parameter=1')
            ax.grid(alpha=.15)
        axes[0,col].set_title(f'Global {param} sweep: risk response and competitive displacement',loc='left',fontsize=11)
        axes[0,col].set_ylabel('Production F')
        axes[1,col].set_ylabel('Full-list competition rank; up = earlier')
        axes[1,col].invert_yaxis()
        axes[0,col].legend(loc='lower right',fontsize=8.5)
    fig.suptitle('Mechanisms | Scores can stay fixed while ranks change',fontsize=16)
    fig.supxlabel('These are trajectories from simultaneous whole-list sweeps. No single-guide-only parameters were changed.',fontsize=10)
    save(fig,'06_rank_change_mechanisms')


if __name__=='__main__':
    design()
    results_plot()
    sensitivity()
    limitation()
    large_movements()
    movement_mechanisms()
    print('Saved six clear-order figures as PNG/SVG/PDF.')
