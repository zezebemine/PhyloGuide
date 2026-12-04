# Benchmark figures and scoring results

Existing alignment figures (`benchmark.png` and `real_data_benchmark.png/.svg`) keep their current locations. Scoring has three main figures, each supplied as PNG and editable SVG.

| Experiment | PNG | SVG | Computed tables |
|---|---|---|---|
| 1 · CFD detection | [scoring_benchmark1.png](scoring_benchmark1.png) | [SVG](scoring_benchmark1.svg) | [experiment1/](scoring_results/experiment1/) |
| 2 · CFD and GUIDE-seq intensity | [scoring_benchmark2.png](scoring_benchmark2.png) | [SVG](scoring_benchmark2.svg) | [experiment2/](scoring_results/experiment2/) |
| 3 · Controlled CTSI/F ranking and parameter effects | [scoring_benchmark3.png](scoring_benchmark3.png) | [SVG](scoring_benchmark3.svg) | [experiment3/](scoring_results/experiment3/RESULTS.md) |

## Experiment 1 · Detection

![Experiment 1: ROC and precision–recall](scoring_benchmark1.png)

Rows: ROC and precision–recall. Columns: all reported PAMs, NGG only, and NGG with at most three substitutions. Curves compare CFD with negative mismatch count. All-candidate CFD AUROC is 0.916 and AP is 0.118; NGG-only CFD AP (0.130) is below the mismatch baseline (0.190). Positive prevalence and candidate scope affect interpretation. This evaluates site-level detection, not quantitative cleavage or complete CTSI/F.

## Experiment 2 · Intensity

![Experiment 2: GUIDE-seq intensity](scoring_benchmark2.png)

Left: CFD versus off-target reads divided by the corresponding guide's intended-site reads; pooled Spearman **ρ = 0.406** across 46 detected sites from 11 guides. Right: within-guide correlations for the five guides with sufficient variation and at least three retained sites. Their mean ρ is **0.099 for CFD**, versus **0.153 for negative mismatch count**. The mixed-guide correlation is descriptive; it does not supersede the weak within-guide result. EMX1 controls, intended sites and 10 alternative gap alignments are excluded from the primary comparison. Positive-only data do not support a detection ROC/AUC.

## Experiment 3 · Combined figure

![Experiment 3: expected order, sensitivity and mechanisms](scoring_benchmark3.png)

- **A · Expected order and F:** eight scenarios, twelve distinct guide levels each. Default scores satisfy 528/528 predefined within-scenario relations and all eight complete chains.
- **B · Parameter sensitivity:** scan `s0` or `i0` from 0.1 to 10 for the entire 96-guide list, with the other parameter fixed at 1. Show preserved within-scenario ordering and movement of global ranks.
- **C · Rank-change mechanisms:** track representative guides' F and ranks. Rank changes can arise from a guide's own penalty or from competitors moving while its own F stays fixed.

This is controlled directional consistency, not measured biological accuracy. No reference total order is assigned between scenarios. The separate benefit–risk compensation limitation and the complete rank-movement tables remain in the [experiment-3 report](scoring_results/experiment3/RESULTS.md).

## Reproduce

Code, experimental inputs, provenance and commands are documented in [`Project13_benchmark_scoring/README.md`](../Project13_benchmark_scoring/README.md). Replotting and rerunning now write all outputs under this directory. Named external reruns and large reproducible synthetic intermediate files are excluded from Git.
