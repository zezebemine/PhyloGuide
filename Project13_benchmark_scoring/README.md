# Scoring benchmark

Three independent experiments evaluate the production scoring module:

1. **Detection:** compare CFD and negative mismatch count against CRISPOR experimental detection labels using AUROC and AP. Retain tied scores and bootstrap whole 20-nt spacer groups.
2. **Intensity:** compare CFD with Elevation GUIDE-seq read counts. The main analysis excludes the EMX1 control, intended sites and alternative gap alignments. Report both within-guide Spearman correlations and the descriptive pooled correlation after normalization to each guide's intended-site reads.
3. **Controlled CTSI/F ranking:** run searching and scoring for eight scenarios with twelve ordered levels each. Check predefined within-scenario orders and scan `s0`/`i0` over `0.1, 0.2, 0.5, 1, 2, 5, 10`. [Synthetic design](synthetic_control/README.md).

This directory contains **code and necessary inputs only**. All figures, computed tables, audit records and result reports are under [`../benchmark_figures/`](../benchmark_figures/README.md).

## Inputs and outputs

| Location | Contents |
|---|---|
| `data/published/detection.csv` | Author-provided guide/target sequences, detection labels and author CFD for parity checks; no project predictions |
| `data/published/elevation.csv` | Published GUIDE-seq sequences, reads and source-derived annotations, including controls and intended sites |
| `data/sources.json` | Paper URLs, original file hashes and CSV projection rules |
| `synthetic_control/data/` | Fixed synthetic conditions, candidate sequences and expected within-scenario relations |
| `../benchmark_figures/scoring_benchmark1.png/.svg` | Detection ROC and precision–recall curves |
| `../benchmark_figures/scoring_benchmark2.png/.svg` | GUIDE-seq intensity comparisons |
| `../benchmark_figures/scoring_benchmark3.png/.svg` | One combined figure: expected order/F, parameter sensitivity and rank-change mechanisms |
| `../benchmark_figures/scoring_results/experiment1–3/` | Computed tables, audit records and result reports |

## Reproduce from the repository root

```bash
python -m pip install -r requirements-benchmark.txt

# Redraw published evidence; no rescoring or bootstrap
python -m Project13_benchmark_scoring plot
python -m Project13_benchmark_scoring plot-intensity
python -m Project13_benchmark_scoring plot-synthetic

# Recompute external experiments into scoring_results/experiment1–2/rerun/
python -m Project13_benchmark_scoring run --label rerun
python -m Project13_benchmark_scoring run-intensity --label rerun

# Rebuild synthetic inputs, search, score, evaluate, plot and check
python -B -X utf8 -m Project13_benchmark_scoring run-synthetic

# Example: plot recomputed external results
python -m Project13_benchmark_scoring plot \
  --results benchmark_figures/scoring_results/experiment1/rerun/detection.csv \
  --image benchmark_figures/scoring_results/experiment1/rerun/detection.png
python -m Project13_benchmark_scoring plot-intensity \
  --results benchmark_figures/scoring_results/experiment2/rerun \
  --image benchmark_figures/scoring_results/experiment2/rerun/intensity.png

python -B -m unittest discover -s tests -p test_scoring_benchmark.py -v
```

`--image` accepts `.png` or `.svg` for the two external plots. The synthetic plotting command writes both formats of its combined figure. External reruns default to 1,000 bootstrap draws and seed 13; local named reruns and large synthetic intermediate files are ignored by Git.

## Interpretation

Detection is retrospective evidence about the CFD component, not a validation of bulge extensions or complete CTSI/F. GUIDE-seq counts are assay signals rather than absolute cutting probabilities; the positive-only intensity table cannot support AUROC/AP. Pooled sites remain clustered by guide, so pooled correlation does not replace the within-guide comparison. Synthetic ordering checks direction and implementation, not wet-lab accuracy or biologically optimal penalty parameters.

## References

- Doench, J. G., et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology*, 34, 184–191. [doi:10.1038/nbt.3437](https://doi.org/10.1038/nbt.3437)
- Haeussler, M., et al. (2016). Evaluation of off-target and on-target scoring algorithms and integration into the guide RNA selection tool CRISPOR. *Genome Biology*, 17, 148. [doi:10.1186/s13059-016-1012-2](https://doi.org/10.1186/s13059-016-1012-2)
- Listgarten, J., et al. (2018). Prediction of off-target activities for the end-to-end design of CRISPR guide RNAs. *Nature Biomedical Engineering*, 2, 38–47. [doi:10.1038/s41551-017-0178-6](https://doi.org/10.1038/s41551-017-0178-6)
