<h1 align="center">
  <img src="assets/phyloguide-logo.png" alt="PhyloGuide" width="520">
</h1>

![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![Core Dependencies](https://img.shields.io/badge/Core%20Dependencies-Standard%20Library%20Only-brightgreen)
![Interface](https://img.shields.io/badge/Interface-CLI%20%26%20Python%20API-informational)

**Phylogenetic Scope-Based CRISPR-Cas9 Guide RNA Design**

PhyloGuide identifies and ranks candidate SpCas9 guide RNAs (gRNAs) targeting a selected gene across a defined phylogenetic group while minimizing predicted off-target matches in excluded species and background genes.

[Highlights](#benchmark-highlight) · [Pipeline](#pipeline-overview) · [Quick Start](#quick-start) · [Inputs & Outputs](#inputs-and-outputs) · [Parameters](#key-parameters) · [Benchmarks](#benchmarks) · [Testing](#testing)

---

## Benchmark Highlight

**Six-hominoid *HBB* case study (Ensembl release 116).** Searching 48 candidate guides from *Pan troglodytes* and *Pan paniscus* *HBB* against 18 orthologous gene loci (*HBB*, *HBD*, and *HPRT1* across 6 hominoids; 294,386 called bp):

| Query Scale | PAM-Site Recall | Median Batch Runtime | Peak RSS |
| :--- | :--- | :--- | :--- |
| **48** guides · **18** gene loci | **100%** (788 / 788 PAM sites; 5,264 alignments) | **1.37 s** indexed vs **127.22 s** exhaustive (**92.8×** speedup) | **155.4 MiB** |

![Real-data six-hominoid benchmark comparing PhyloGuide indexed search, independent exhaustive enumeration, SWOffinder, and BLAST+](benchmark_figures/real_data_benchmark.png)

*Panels A–B show the hominoid phylogeny and 18 searched loci (target Pan HBB highlighted in orange). Panels C–E compare total batch runtime, peak process-tree RSS, and PAM-site recall across three fresh-process repeats ([SVG](benchmark_figures/real_data_benchmark.svg), [full protocol](Project13_benchmark_alignment/README.md)).*

---

## Pipeline Overview

PhyloGuide connects three decoupled modules under a unified CLI and Python API (`PhyloGuide/`):

| Stage | Module | Role |
| :--- | :--- | :--- |
| 1. Data Generation | [`Project13_generating`](Project13_generating/README.md) | Simulates exon/intron gene families along a balanced phylogenetic tree with controlled conservation, in-frame exonic indels, and PAM-distal off-target copies; also imports custom FASTA/tree datasets. |
| 2. Indexed Alignment | [`Project13_searching`](Project13_searching/README.md) | Scans both strands for canonical `NGG` PAM motifs into a **20-nt PAM index**, filters candidates via a pigeonhole **short-segment index**, and enumerates all valid mismatch and RNA/DNA bulge alignments via bounded depth-first search. |
| 3. Scope Scoring & Visualization | `Project13_scoring` + `PhyloGuide/coverage.py` | Scores alignments with site-level CFD (Doench et al., 2016) including single-bulge lookup, retains the highest score per physical PAM site, ranks guides via a composite phylogenetic specificity score (`C`, `T`, `S`, `I`, and `F`), and exports an offline interactive species-tree coverage viewer. |

The three core modules do not import one another and require **only the Python 3.10+ standard library**.

---

## Quick Start

### 1. Clone the Repository

```bash
git clone https://github.com/zezebemine/PhyloGuide.git
cd PhyloGuide
```

No package installation is required to run the core pipeline.

### 2. End-to-End Run (Synthetic Dataset)

Generate a reproducible synthetic benchmark (`v0`: 8 species, 3 genes, 72 exon fragments) and run searching, scoring, and tree visualization for the `wanted` phylogenetic scope:

```bash
python -m PhyloGuide generate --preset v0 --seed 13 --out generated_data
python -m PhyloGuide run --dataset generated_data --scope wanted --out output
```

Open `output/coverage/coverage.html` in any browser (offline, zero third-party dependencies) to switch across ranked candidates, inspect per-species target hits and `T`/`S`/`I` CFD sums on the phylogenetic tree topology, and export SVG tree figures.

Adjust off-target penalty scales at runtime with `--s0` and `--i0`, or target a wider/narrower scope with `--scope`:

```bash
python -m PhyloGuide run --dataset generated_data --scope wanted_near --s0 2 --i0 0.5 --out output_near
```

### 3. Run on Custom Reference Sequences

Supply your own `sequences.fasta`, `refs.tsv` (species, gene, and fragment metadata), and `task.json` (wanted/unwanted species and per-species target gene IDs):

```bash
python -m PhyloGuide search \
  --fasta path/to/sequences.fasta \
  --refs path/to/refs.tsv \
  --task path/to/task.json \
  --out search_output

python -m PhyloGuide score \
  --search-dir search_output \
  --task path/to/task.json \
  --out scoring_output
```

Interactive walkthroughs are also available in [`demo/PhyloGuide_python_demo.ipynb`](demo/PhyloGuide_python_demo.ipynb) and [`demo/PhyloGuide_cli_demo.ps1`](demo/PhyloGuide_cli_demo.ps1).

---

## Inputs and Outputs

### Output Layout

Running `python -m PhyloGuide run ... --out output` writes:

```text
output/
├── genes.json                  # Standardized reference sequence records
├── task.json                   # Wanted/unwanted species and target gene IDs
├── tree.nwk                    # Phylogenetic tree used for coverage visualization
├── bundle.json                 # All enumerated PAM-site alignments and metadata
├── scoring/
│   ├── scored_hits.tsv         # Scoreable alignments with CFD and selected-site flags
│   ├── skipped_hits.tsv        # Unsupported bulge alignments (excluded from aggregation)
│   ├── species_scores.tsv      # Per-guide, per-species target and off-target sums
│   ├── ranked_guides.tsv       # Final C, T, S, I, F scores and ranks
│   └── scoring_run.json        # Run metadata, parameters, and partial-CFD audit
└── coverage/
    ├── coverage.html           # Offline interactive coverage tree viewer for all candidates
    ├── top_guide.svg           # Static SVG tree for the Rank 1 guide
    └── species_coverage.tsv    # Per-guide, per-species coverage and risk summary
```

Columns in `scoring/ranked_guides.tsv`: `guide_id`, `guide_seq`, `wanted_coverage`, `unwanted_coverage`, `C`, `T`, `S`, `I`, `s0`, `i0`, `F`, `rank`, `eligible`, and `eligible_rank`.

### Python API

```python
from PhyloGuide import generate, score, search
from PhyloGuide.pipeline import load_generated_inputs

generate(preset="v0", seed=13, output_dir="generated_data/v0")
_, task = load_generated_inputs("generated_data/v0", scope="wanted", stream=True)

bundle = search(
    "generated_data/v0/sequences.fasta",
    "generated_data/v0/refs.tsv",
    task,
    output_dir="search_output",
)
result = score(bundle, task, output_dir="scoring_output")
top_guides = result.guides[:5]
```

---

## Key Parameters

| Module | Parameter | Default | Description & Selection Guidance |
| :--- | :--- | :--- | :--- |
| Generation | `--preset` | `v0` | Simulation scale (`v0`–`v3`: 8–32 taxa, 3–30 planted similar copies) |
| Generation | `--seed` | `13` | Random seed for deterministic dataset generation |
| Generation | `--scope` | `wanted` | Target species scope (`wanted`, `wanted_near`, or `single`) |
| Searching | `max_edit_distance` ($k$) | `3` | Maximum mismatches plus bulge nucleotides |
| Searching | `max_rna/dna/total_bulge_nt` | `1` | Per-strand and total bulge caps (keep total `0` or `1` when scoring) |
| Searching | `use_seed_filter` | `True` | Enables the pigeonhole short-segment index (`False` runs exhaustive search) |
| Scoring | `--s0`, `--i0` | `1.0` | Damping scales for out-of-scope ($S$) and non-target-gene ($I$) risk in $F$ |

### Scoring Formulation

For wanted species $W$ and unwanted species $U$, with site-level CFD scores $d_h$ (maximum calculable alignment per physical PAM site) over eligible target-gene sites $\mathcal{T}_s$, out-of-scope target sites $\mathcal{S}_s$, and non-target-gene sites $\mathcal{I}_s$:

$$C = C_W(1 - C_U), \quad T = \frac{\sum_{s \in W}\sum_{h \in \mathcal{T}_s} d_h}{|W|}, \quad S = \frac{\sum_{s \in U}\sum_{h \in \mathcal{S}_s} d_h}{|U|}, \quad I = \frac{\sum_{s \in W \cup U}\sum_{h \in \mathcal{I}_s} d_h}{|W| + |U|}$$

$$F = \frac{C \, T}{(1 + S/s_0)(1 + I/i_0)}$$

where $C_W$ and $C_U$ are exact (gap-free, zero-mismatch) target-gene coverage fractions in $W$ and $U$.

---

## Benchmarks

Optional benchmark and plotting scripts require the Python packages in `requirements-benchmark.txt` (`matplotlib`, `numpy`, `pandas`, `psutil`, `scipy`):

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-benchmark.txt
```

- **Alignment Benchmark** ([full documentation](Project13_benchmark_alignment/README.md) · [simulation figure](benchmark_figures/benchmark.png)):
  - Recovers **100%** of exhaustive PAM sites across all 24 simulated parameter levels (0.14–3.4 s) and all 788 sites / 5,264 alignments in the six-hominoid real dataset (**1.37 s** vs **127.22 s** independent exhaustive; **92.8×** speedup), compared with 82.5% recall for SWOffinder and 53.6% for BLAST+.
  - Reproduce or replot:
    ```bash
    .venv/bin/python -m Project13_benchmark_alignment plot --suite simulation
    .venv/bin/python -m Project13_benchmark_alignment plot --suite real
    .venv/bin/python -m Project13_benchmark_alignment run --suite real --label my_run
    ```

- **Scoring Benchmark** ([full documentation](Project13_benchmark_scoring/README.md) · [all scoring figures and results](benchmark_figures/README.md)):
  - **Experimental CRISPOR off-target detection** (26,052 pairs, 154 positives): CFD achieved **AUROC 0.916** vs **0.833** for mismatch counting (and **0.776** vs **0.653** on `NGG` sites with $\le 3$ substitutions).
  - **Elevation GUIDE-seq intensity**: pooled normalized Spearman ρ = **0.406**; macro within-guide ρ = **0.099** across five evaluable guides. Pooled correlation is descriptive and does not replace within-guide evidence.
  - **Controlled synthetic CTSI/$F$ ordering** (96 guides across 8 scenarios × 12 levels): satisfied **528 / 528** predefined within-scenario ranking relations under default $s_0 = i_0 = 1$.
  - Reproduce or replot:
    ```bash
    .venv/bin/python -m Project13_benchmark_scoring run --label rerun
    .venv/bin/python -m Project13_benchmark_scoring plot
    .venv/bin/python -m Project13_benchmark_scoring plot-intensity
    .venv/bin/python -B -X utf8 -m Project13_benchmark_scoring run-synthetic
    ```

---

## Testing

Run the unit test suite from the repository root:

```bash
python -B -m unittest discover -s tests -v
```

See [`Project13_generating/README.md`](Project13_generating/README.md) for the optional pre-generation steps used by legacy generator reference-scan tests.

---

## Repository Structure

```text
PhyloGuide/
├── PhyloGuide/                       # Unified CLI, Python API & coverage tree viewer
├── Project13_generating/             # Evolutionary synthetic dataset generator (+ README)
├── Project13_searching/              # 20-nt PAM index, short-segment filter & DFS aligner (+ README)
├── Project13_scoring/                # Site-level CFD, bulge lookup & CTSI/F ranking
├── Project13_benchmark_alignment/    # Simulated & hominoid alignment benchmarks (+ README)
├── Project13_benchmark_scoring/      # Scoring benchmark code and required inputs (+ README)
├── benchmark_figures/                # Published PNG/SVG figures and scoring result tables
├── demo/                             # CLI script and Jupyter notebook demos
├── tests/                            # Unit and integration tests
└── requirements-benchmark.txt        # Optional benchmark & plotting dependencies
```

---

## Scope & Limitations

- **Sequence-based ranking**: Final $F$ scores balance predicted on-target support against off-target risk based on sequence properties rather than experimentally calibrated editing probabilities.
- **Single-bulge CFD coverage**: Combined search-and-scoring runs should keep `max_total_bulge_nt` at `0` or `1`. Unsupported single-bulge positions (`RNA` p20; `DNA` p1–p2) are skipped during CFD aggregation, exported to `scoring/skipped_hits.tsv`, and recorded via `partial_cfd` in `scoring_run.json` rather than imputed.
- **PAM rule**: Indexing targets canonical SpCas9 `NGG` PAM sites with complete 20-nt upstream context on both strands of each input reference fragment.

---

## References

- Wood, D. E., & Salzberg, S. L. (2014). Kraken: ultrafast metagenomic sequence classification using exact alignments. *Genome Biology*, 15, R46. [doi:10.1186/gb-2014-15-3-r46](https://doi.org/10.1186/gb-2014-15-3-r46)
- Doench, J. G., et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology*, 34, 184–191. [doi:10.1038/nbt.3437](https://doi.org/10.1038/nbt.3437)
- Haeussler, M., et al. (2016). Evaluation of off-target and on-target scoring algorithms and integration into the guide RNA selection tool CRISPOR. *Genome Biology*, 17, 148. [doi:10.1186/s13059-016-1012-2](https://doi.org/10.1186/s13059-016-1012-2)
- Listgarten, J., et al. (2018). Prediction of off-target activities for the end-to-end design of CRISPR guide RNAs. *Nature Biomedical Engineering*, 2, 38–47. [doi:10.1038/s41551-017-0178-6](https://doi.org/10.1038/s41551-017-0178-6)
- Yaish, O., Asif, M., & Orenstein, Y. (2024). A fast and accurate algorithm for CRISPR-Cas9 off-target search with bulges (SWOffinder). *iScience*, 27(1), 108642. [doi:10.1016/j.isci.2023.108642](https://doi.org/10.1016/j.isci.2023.108642)
- Perelman, P., et al. (2011). A molecular phylogeny of living primates. *PLoS Genetics*, 7(3), e1001342. [doi:10.1371/journal.pgen.1001342](https://doi.org/10.1371/journal.pgen.1001342)
