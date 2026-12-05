# Experiment 3 Results

## 1. Default Ranking Results

| Metric | Result |
|---|---:|
| Predefined within-scenario comparisons | 528 |
| Strict agreement | 528/528 |
| Ties | 0 |
| Reversed order | 0 |
| Complete 12-level chains in agreement | 8/8 |
| Mean within-scenario Kendall tau-b | 1.0 |

## 2. Expected Levels

[Full set of design conditions](../../../Project13_benchmark_scoring/experiment3_synthetic/data/candidates.tsv)

## 3. F Scores by Scenario

| Scenario | Guide IDs | Level 1 F | Level 12 F | Distinct F scores | Comparisons in strict agreement |
|---|---|---:|---:|---:|---:|
| Wanted target precision | g001–g012 | 1 | 0.0451389 | 12 | 66/66 |
| Additional wanted target | g013–g024 | 2 | 1.54167 | 12 | 66/66 |
| Wanted species coverage | g025–g036 | 1 | 0.00694444 | 12 | 66/66 |
| Cross-species risk count | g037–g048 | 1 | 0.153846 | 12 | 66/66 |
| Other-gene risk count | g049–g060 | 1 | 0.153846 | 12 | 66/66 |
| Cross-species risk similarity | g061–g072 | 0.860927 | 0 | 12 | 66/66 |
| Other-gene risk similarity | g073–g084 | 0.860927 | 0.5 | 12 | 66/66 |
| Coverage down, risk up | g085–g096 | 1 | 0.000164366 | 12 | 66/66 |

![Experiment 3: expected order and F, parameter sensitivity, and rank-change mechanisms](../../figures/scoring_benchmark3.png)

[baseline.tsv](baseline.tsv) · [within_group_ranks.tsv](within_group_ranks.tsv)

## 4. Parameter Sensitivity Across the Full Ranking

| Parameter value | Mean absolute rank change, s0 sweep | Mean absolute rank change, i0 sweep |
|---:|---:|---:|
| 0.1 | 8.719 | 9.292 |
| 0.2 | 6.667 | 6.885 |
| 0.5 | 3.177 | 3.260 |
| 1 | 0.000 | 0.000 |
| 2 | 3.052 | 3.271 |
| 5 | 5.781 | 6.271 |
| 10 | 7.406 | 7.729 |

### 4.1 Changes of At Least 10 Ranks

| Global setting | Changed by at least 10 ranks | Own F changed | Own F unchanged |
|---|---:|---:|---:|
| s0=0.1 | 50 | 21 | 29 |
| s0=10 | 38 | 13 | 25 |
| i0=0.1 | 50 | 22 | 28 |
| i0=10 | 38 | 16 | 22 |

[All guides that changed by at least 10 ranks](large_rank_changes.tsv)

### 4.2 Selected Rank Changes

| Global setting | Guide | Baseline S / I | F change | Rank change |
|---|---|---|---|---|
| s0=10 | g048 | 5.5 / 0 | 0.153846 → 0.645161 | 79 → 53 |
| s0=0.1 | g040 | 1.5 / 0 | 0.4 → 0.0625 | 53 → 72 |
| i0=10 | g060 | 0 / 5.5 | 0.153846 → 0.645161 | 79 → 55 |
| i0=0.1 | g052 | 0 / 1.5 | 0.4 → 0.0625 | 53 → 73 |
| s0=10 | g073 | 0 / 0.161538 | 0.860927 → 0.860927 | 19 → 31 |
| s0=0.1 | g030 | 0 / 0 | 0.340278 → 0.340278 | 57 → 45 |

[rank_change_crossings.tsv](rank_change_crossings.tsv)

## 5. Separate Limitation Example

[Full values for the benefit–risk trade-off example](limitation.tsv)

## 6. Scope of Evidence

[audit.json](audit.json) · [order_audit.json](order_audit.json)
