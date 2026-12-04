# Alignment Benchmark (`Project13_benchmark_alignment`)

Independent alignment benchmark comparing **PhyloGuide indexed search**, **independent exhaustive enumeration**, **SWOffinder**, and **NCBI BLAST+** on identical reference DNA sequences and guide batches. All paths below (`data/`, `results/`, `tools/`) are relative to `Project13_benchmark_alignment/`, and all commands are executed from the repository root.

## Overview

- **Simulated suite**: Evaluates runtime, peak process-tree RSS, and PAM-site recall across 8 controlled experimental factors (24 parameter levels across 3 random seeds: `13`, `29`, `47`). Published summary figure: [`benchmark_figures/benchmark.png`](../benchmark_figures/benchmark.png).
- **Real-data case study**: Six hominoids from Ensembl release 116 (*Pan troglodytes*, *Pan paniscus*, *Homo sapiens*, *Gorilla gorilla*, *Pongo abelii*, *Nomascus leucogenys*) across three orthologous loci (*HBB*, *HBD*, *HPRT1*; 18 gene regions, 294,386 called bp after splitting on 378 `N` bases), targeting *Pan* *HBB* with 48 candidate guides across 3 fresh-process repeats. Published figure: [`benchmark_figures/real_data_benchmark.png`](../benchmark_figures/real_data_benchmark.png) ([SVG](../benchmark_figures/real_data_benchmark.svg)).

## Dependencies & Setup

Requires Python 3.10+. Install the Python benchmark dependencies from the repository root:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-benchmark.txt
```

Verified benchmark environment: Python 3.12.16, Matplotlib 3.11.2, NumPy 2.5.5, pandas 3.1.1, psutil 7.2.2, and SciPy 1.18.1.

Replotting from the published CSVs in `data/published/` requires only the Python plotting dependencies above (no Java, SWOffinder, or BLAST+ needed):

```bash
.venv/bin/python -m Project13_benchmark_alignment plot --suite simulation
.venv/bin/python -m Project13_benchmark_alignment plot --suite real
.venv/bin/python -m Project13_benchmark_alignment plot --suite real \
  --image benchmark_figures/real_data_benchmark.svg
```

### Optional Third-Party Comparators (`tools/`)

`Project13_benchmark_alignment/tools/` is ignored by Git. To re-run timing comparisons against SWOffinder and BLAST+, install both tools under `Project13_benchmark_alignment/tools/`:

1. **Java JDK**: Required to compile and run SWOffinder (published measurements used OpenJDK 25.0.2; upstream tested on JDK 17+). Verify with `java -version` and `javac -version`.
2. **SWOffinder** ([OrensteinLab/SWOffinder](https://github.com/OrensteinLab/SWOffinder), pinned commit `c35d4183cef2f758fb22c2be66edb6919ea10171`):

```bash
mkdir -p Project13_benchmark_alignment/tools
git clone https://github.com/OrensteinLab/SWOffinder.git Project13_benchmark_alignment/tools/SWOffinder
git -C Project13_benchmark_alignment/tools/SWOffinder checkout c35d4183cef2f758fb22c2be66edb6919ea10171
javac -d Project13_benchmark_alignment/tools/SWOffinder/bin \
  Project13_benchmark_alignment/tools/SWOffinder/SmithWatermanOffTarget/*.java
```

3. **NCBI BLAST+ 2.17.0** ([download archive](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/)): download the matching platform archive (`aarch64-macosx`, `x64-macosx`, `x64-linux`, or `aarch64-linux`) and unpack into `Project13_benchmark_alignment/tools/ncbi-blast-2.17.0+/`.

Custom tool paths can also be supplied via CLI flags without modifying code:

```bash
.venv/bin/python -m Project13_benchmark_alignment run --suite real --label tool_check \
  --swoffinder /path/to/SWOffinder \
  --blast-bin /path/to/blast/bin \
  --java /path/to/jdk/bin/java
```

## Running Benchmarks

```bash
# Re-run the real-data hominoid benchmark
.venv/bin/python -m Project13_benchmark_alignment run --suite real --label my_real_run

# Re-run the base simulated scaling and parameter sweeps
.venv/bin/python -m Project13_benchmark_alignment run --suite simulation --label my_sim_base

# Generate and run supplementary 3-kb factor sweeps, then merge and plot
.venv/bin/python -m Project13_benchmark_alignment.guidance_sweeps
.venv/bin/python -m Project13_benchmark_alignment run --suite simulation \
  --data Project13_benchmark_alignment/data/guidance --label my_sim_sweeps
.venv/bin/python -m Project13_benchmark_alignment.guidance_results \
  --base Project13_benchmark_alignment/results/my_sim_base/simulation.csv \
  --supplement Project13_benchmark_alignment/results/my_sim_sweeps/simulation.csv
.venv/bin/python -m Project13_benchmark_alignment plot --suite simulation \
  --results Project13_benchmark_alignment/results/my_sim_base/simulation.csv \
  --panel-c Project13_benchmark_alignment/results/guidance_aligned/panel_c.csv
```

### Python Interface

```python
from Project13_benchmark_alignment import BenchmarkConfig, BenchmarkRunner

runner = BenchmarkRunner(BenchmarkConfig())
results = runner.run(suite="real", label="my_real_run")
runner.plot("real", results)
```

## Simulated Experimental Design

Baseline reference library: 8 species × (1 target gene + 2 background genes), 9 kb target gene span, 24 query guides, summarized across seeds 13, 29, and 47 (within-seed median, then across-seed median and min–max range).

| Factor (Panel C) | Levels & Control Strategy |
| :--- | :--- |
| Target gene span | 3, 9, 21 kb (background gene lengths scaled proportionally) |
| Species count | 8, 16, 32 species |
| Database size | 2, 5, 10 background genes per species (species count fixed) |
| PAM density | 69, 103, 144 PAM sites/kb (3 kb span; varied via background GC content) |
| Phylogenetic divergence | Branch length multiplier 0.5×, 1×, 2× |
| Sequence conservation | 25%, 50%, 75% protected ancestral CDS |
| Allowed mismatches | 1, 2, 3 substitutions with gaps disabled (3 kb span) |
| Non-target site hits | Three equal-size batches of 8 guides with median 29, 49, 87 off-target sites (3 kb span) |

## Measurement Protocol & Real-Data Provenance

- **Common search rules**: Exact `NGG` PAM, total bulge $\le 1\text{ nt}$, total edit distance $\le 3$ (except in the mismatch-limit sweep).
- **Exhaustive baseline**: Iterates over all indexed PAM sites and calls `Project13_generating.refscan.exhaustive` for independent gap enumeration. The published real-data and simulation measurements (`data/published/real.csv`, `simulation.csv`, and `panel_c.csv`) were rerun using this independent exhaustive baseline. The simulation rerun covers all 51 original cases and 27 supplementary cases.
- **Timing & memory**: Wall time includes index build, batch search, subprocess launch, and output parsing (excluding shared input conversion and digest verification). Memory is measured externally by sampling worker + child process-tree RSS every 2 ms (including JVM for SWOffinder).
- **Third-party evaluation**: Native outputs from SWOffinder and BLAST+ (`blastn-short`) are normalized strictly against the common PAM, coordinate, and edit rules without rescue re-alignment. Physical PAM sites are partitioned into disjoint `gap_free_possible` (523 sites in the real case) and `bulge_required` (265 sites) classes.
- **Real-data sources**: Frozen Ensembl 116 sequences, coordinates, and SHA256 manifests live in `data/real/`. Note that orangutan *HBD* retains its Ensembl annotation symbol `GLNA2`. The displayed hominoid topology is pruned directly from the Ensembl Compara release 115 species tree (consistent with Perelman et al., 2011, *PLoS Genetics* 7:e1001342); horizontal branch lengths in the figure do not encode divergence times.
