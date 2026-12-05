"""One editable experiment-3 figure: expected order, sensitivity and mechanisms."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from . import DEFAULT_IMAGE, HERE, RESULTS
from ..common import VALUES, read_tsv

FAMILY_LABELS = {
    'target_precision': 'Wanted target precision',
    'target_supplement': 'Additional wanted target',
    'wanted_coverage': 'Wanted species coverage',
    'S_count': 'Cross-species risk count',
    'I_count': 'Other-gene risk count',
    'S_similarity': 'Cross-species risk similarity',
    'I_similarity': 'Other-gene risk similarity',
    'joint_dominance': 'Coverage down, risks up',
}
TEAL, ORANGE = '#147D92', '#CA7339'


def expected_order(fig):
    candidates = read_tsv(HERE / 'data/candidates.tsv')
    baseline = {r['guide_id']: r for r in read_tsv(RESULTS / 'baseline.tsv')}
    metrics = read_tsv(RESULTS / 'order_metrics.tsv')
    axes = fig.subplots(2, 4)
    for index, (ax, (family, label)) in enumerate(zip(axes.flat, FAMILY_LABELS.items())):
        members = sorted((r for r in candidates if r['family'] == family), key=lambda r: int(r['level']))
        scores = [float(baseline[r['guide_id']]['F']) for r in members]
        ax.bar(range(1, 13), scores, width=.76, color=TEAL)
        if family == 'joint_dominance':
            ax.set_yscale('log')
            ax.set_ylim(min(scores) * .45, max(scores) * 2.2)
            ax.set_ylabel('F (log scale)')
        else:
            ax.set_ylim(0, max(scores) * 1.22)
            ax.set_ylabel('F')
        for position in (0, 11):
            value = scores[position]
            y = value * 1.2 if family == 'joint_dominance' else value + max(scores) * .04
            ax.text(position + 1, y, f'{value:.3g}', ha='center', fontsize=8)
        metric = next(r for r in metrics if r['parameter'] == 'default' and r['family'] == family)
        ax.set_title(f'A{index + 1}  {label}\n'
                     f"{members[0]['guide_id']}–{members[-1]['guide_id']}; "
                     f"{metric['correct']}/{metric['total_pairs']} relations", loc='left', fontsize=10)
        ax.set(xlim=(.3, 12.7), xticks=range(1, 13), xlabel='Expected level (one guide per bar)')
        ax.grid(axis='y', alpha=.15)
    overall = next(r for r in metrics if r['parameter'] == 'default' and r['family'] == 'all')
    fig.suptitle(f"A  Expected order and F | {overall['correct']}/{overall['total_pairs']} relations; "
                 f"{overall['exact_chains']}/{overall['chains']} ordered chains; s₀ = i₀ = 1",
                 fontsize=15, weight='bold')
    fig.supxlabel('Within each scenario, levels run from preferred (1) to less preferred (12). '
                  'There is no reference order between scenarios.', fontsize=10)


def parameter_sensitivity(fig):
    metrics = read_tsv(RESULTS / 'order_metrics.tsv')
    movement = read_tsv(RESULTS / 'global_summary.tsv')
    axes = fig.subplots(2, 2)
    for column, parameter in enumerate(('s0', 'i0')):
        selected = [r for r in metrics if r['parameter'] == parameter and r['family'] == 'all']
        axes[0, column].plot([float(r['value']) for r in selected],
                             [float(r['strict_pair_agreement']) for r in selected], 'o-', color=TEAL)
        axes[0, column].set(ylim=(0, 1.08), ylabel='Within-scenario pair agreement',
                            title=f'B{column + 1}  {parameter}: expected order')
        selected = [r for r in movement if r['parameter'] == parameter]
        axes[1, column].plot([float(r['value']) for r in selected],
                             [float(r['mean_abs_rank_change']) for r in selected], 'o-', color=ORANGE)
        axes[1, column].set(ylabel='Mean |rank change| vs default',
                            title=f'B{column + 3}  {parameter}: full-list movement')
        for ax in axes[:, column]:
            sweep_axis(ax, parameter)
    fig.suptitle('B  Parameter sensitivity | all 96 guides change together', fontsize=14, weight='bold')
    fig.supxlabel('The other parameter stays at 1; dashed line = default.\n'
                  'Cross-scenario movement measures sensitivity, not accuracy.', fontsize=10)


def rank_mechanisms(fig):
    rows = read_tsv(RESULTS / 'rank_change_cases.tsv')
    baseline = {r['guide_id']: r for r in read_tsv(RESULTS / 'baseline.tsv')}
    selected_ids = {'s0': ['g048', 'g040', 'g073', 'g030'],
                    'i0': ['g060', 'g052', 'g040', 'g030']}
    colors = [TEAL, ORANGE, '#76519A', '#46535F']
    axes = fig.subplots(2, 2)
    for column, parameter in enumerate(('s0', 'i0')):
        for guide, color in zip(selected_ids[parameter], colors):
            selected = sorted((r for r in rows if r['guide_id'] == guide and r['parameter'] == parameter),
                              key=lambda r: float(r['value']))
            base = baseline[guide]
            label = f"{guide}: S={float(base['S']):.3g}, I={float(base['I']):.3g}"
            for row, key in enumerate(('new_F', 'new_rank')):
                axes[row, column].plot([float(r['value']) for r in selected],
                                        [float(r[key]) for r in selected], 'o-', ms=4,
                                        color=color, label=label)
        axes[0, column].set(ylabel='F', title=f'C{column + 1}  Global {parameter}: score response')
        axes[1, column].set(ylabel='Full-list rank (up = earlier)',
                            title=f'C{column + 3}  Global {parameter}: rank response')
        axes[1, column].invert_yaxis()
        axes[0, column].legend(loc='upper left', bbox_to_anchor=(0, .94), fontsize=8, frameon=False)
        for ax in axes[:, column]:
            sweep_axis(ax, parameter)
    fig.suptitle('C  Rank-change mechanisms | own penalty and competition', fontsize=14, weight='bold')
    fig.supxlabel('Higher s₀/i₀ weakens the corresponding penalty.\n'
                  'A fixed-score guide can move when its competitors change.', fontsize=10)


def sweep_axis(ax, parameter):
    ax.set_xscale('log')
    ax.set_xticks(VALUES, [str(v) for v in VALUES])
    ax.axvline(1, ls='--', color='#9AA4AD', lw=1)
    ax.set_xlabel(f'{parameter} (log scale)')
    ax.grid(alpha=.15)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--image', type=Path, default=DEFAULT_IMAGE,
                        help='Output image path (default: PNG)')
    image = parser.parse_args().image
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'svg.fonttype': 'none'})
    fig = plt.figure(figsize=(24, 17), layout='constrained')
    top, bottom = fig.subfigures(2, 1, height_ratios=[1, 1.05], hspace=.05)
    left, right = bottom.subfigures(1, 2, wspace=.05)
    expected_order(top)
    parameter_sensitivity(left)
    rank_mechanisms(right)
    fig.suptitle('Experiment 3 | Controlled CTSI/F ranking and penalty sensitivity', fontsize=19, weight='bold')
    fig.supxlabel('Synthetic directional consistency and implementation checks; not wet-lab validation '
                  'or calibration of optimal penalty parameters.', fontsize=11)
    image.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(image, dpi=180, facecolor='white')
    plt.close(fig)
    print(f'Saved combined experiment-3 figure to {image}')


if __name__ == '__main__':
    main()
