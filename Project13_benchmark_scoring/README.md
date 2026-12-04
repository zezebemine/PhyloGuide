# Scoring Benchmark (`Project13_benchmark_scoring`)

Independent validation suite for `Project13_scoring`, combining:

1. **Experiment 1 — Experimental off-target detection**: Evaluates site-level CFD scoring against negative mismatch count on the published CRISPOR off-target dataset (Haeussler et al., 2016; 26,052 guide–target pairs, 154 detected positives across 26 unique 20-nt spacers).
2. **Experiment 3 — Controlled synthetic CTSI/`F` ranking & parameter sensitivity**: Verifies directional ranking consistency across 8 controlled scenarios × 12 ordered levels (96 guides, 528 predefined within-scenario pairwise relations) and sweeps `s0` and `i0` across `{0.1, 0.2, 0.5, 1, 2, 5, 10}`. See [`synthetic_control/README.md`](synthetic_control/README.md) and [`synthetic_control/RESULTS.md`](synthetic_control/RESULTS.md) for full details.

## Summary Results

### Experiment 1: CRISPOR Off-Target Detection

Published ROC and precision–recall curves: [`benchmark_figures/scoring_benchmark1.png`](../benchmark_figures/scoring_benchmark1.png) ([SVG](../benchmark_figures/scoring_benchmark1.svg)).

| Candidate Subset | Pairs / Positives | CFD AUROC | Mismatch AUROC | CFD AP | Mismatch AP |
| :--- | ---: | ---: | ---: | ---: | ---: |
| All candidates (`NGG`/`NAG`/`NGA`) | 26,052 / 154 | **0.916** | 0.833 | **0.118** | 0.107 |
| `NGG` only | 8,550 / 136 | **0.840** | 0.816 | 0.130 | **0.190** |
| `NGG`, $\le 3$ substitutions | 886 / 96 | **0.776** | 0.653 | **0.317** | 0.263 |

- Implementation fidelity: Maximum absolute difference between `Project13_scoring` CFD values and the authors' published CFD column is $\approx 5 \times 10^{-13}$.
- Confidence intervals (95%) in `data/published/metrics.csv` are estimated via 1,000 cluster bootstraps (`seed = 13`) resampled by full 20-nt spacer group rather than treating sites from the same guide as independent observations.

### Experiment 3: Controlled CTSI/`F` Ordering

- Across 12 wanted and 4 unwanted species, end-to-end search and scoring matched independent dual-strand NGG enumeration across all 4,044 sites.
- Under default `s0 = i0 = 1`, final `F` scores satisfied **528 / 528** predefined within-scenario pairwise relations across all eight 12-level chains with zero ties or inversions.
- Sweeping `s0` or `i0` preserved all within-scenario orders while shifting global cross-scenario rankings according to risk penalty strength.

## Reproducing & Plotting

Install benchmark dependencies from the repository root (`Python 3.10+`):

```bash
python3 -m pip install -r requirements-benchmark.txt

# Experiment 1: replot from published CSV (no recomputation)
python -m Project13_benchmark_scoring plot

# Experiment 1: recompute CFD scores & bootstrap intervals into results/rerun/
python -m Project13_benchmark_scoring run --label rerun
python -m Project13_benchmark_scoring plot \
  --results Project13_benchmark_scoring/results/rerun/detection.csv \
  --image Project13_benchmark_scoring/results/rerun/detection.png

# Experiment 3: rebuild synthetic data, run full pipeline, plot, and run 12 checks
python -B -X utf8 -m Project13_benchmark_scoring run-synthetic
python -B -X utf8 -m Project13_benchmark_scoring plot-synthetic

# Scoring benchmark unit tests
python -m unittest discover -s tests -p test_scoring_benchmark.py -v
```

## Published Files (`Project13_benchmark_scoring/`)

| Path | Description |
| :--- | :--- |
| `data/published/detection.csv` | 26,052 guide–target pairs with experimental detection labels, recomputed CFD, and mismatch counts |
| `data/published/metrics.csv` | AUROC, AP, paired differences, and 95% cluster-bootstrap intervals across all 3 subsets |
| `data/sources.json` | Upstream repository commit, download URLs, SHA256 digests, and field mappings |
| `synthetic_control/` | Experiment 3 generator, evaluation scripts, summary TSVs, and figures |

## Scope & Limitations

- Experiment 1 is a retrospective evaluation on existing experimental detection labels (overall positive rate 0.59%); CFD AP is lower than mismatch-count AP on the `NGG`-only subset, illustrating dataset-dependent trade-offs.
- Experiment 1 does not validate single-bulge scoring extensions, quantitative cleavage intensity, or biological optimality of `s0`/`i0`.
- Experiment 3 verifies algorithmic and directional consistency under controlled synthetic scenarios rather than wet-lab editing efficiency.

## References

- Haeussler, M., et al. (2016). Evaluation of off-target and on-target scoring algorithms and integration into the guide RNA selection tool CRISPOR. *Genome Biology*, 17, 148. [doi:10.1186/s13059-016-1012-2](https://doi.org/10.1186/s13059-016-1012-2)
- Doench, J. G., et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology*, 34, 184–191. [doi:10.1038/nbt.3437](https://doi.org/10.1038/nbt.3437)
