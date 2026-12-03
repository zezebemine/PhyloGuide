# Project 13 搜索端输入输出规范

搜索端扫描参考 DNA 两条链上的 SpCas9 `20 nt + NGG` 位点，从指定目标物种和目标基因中生成唯一 guide candidate，并在全部输入参考序列中搜索 mismatch、RNA bulge 和 DNA bulge。

主要入口：

```python
from Project13_searching.candidate_searcher import CandidateSearcher

searcher = CandidateSearcher(
    max_edit_distance=3,
    max_rna_bulge_nt=1,
    max_dna_bulge_nt=1,
    max_total_bulge_nt=1,
    use_seed_filter=True,
)

results = searcher.run(
    genes=genes,
    wanted_species=wanted_species,
    target_genes_by_species=target_genes_by_species,
)
```

也可以分开执行：

```python
index, candidates = searcher.build(
    genes,
    wanted_species,
    target_genes_by_species,
)
results = searcher.search()
```

`search()` 必须在 `build()` 之后调用。再次调用 `build()` 会替换原来的索引、候选和搜索结果。

对于生成器输出的 `sequences.fasta` 和 `refs.tsv`，可以逐条读取 reference，
避免全部 DNA 序列同时保存在内存中：

```python
results = searcher.run_from_files(
    fasta_path="dataset/sequences.fasta",
    references_path="dataset/refs.tsv",
    wanted_species=wanted_species,
    target_genes_by_species=target_genes_by_species,
)
```

文件模式每次只准备并扫描一条 FASTA record。20-nt PAM index、candidate 集合和轻量
reference metadata 仍保存在内存中。

## 1. 搜索参数

| 参数 | 默认值 | 要求 | 含义 |
|---|---:|---|---|
| `max_edit_distance` | `3` | 非负整数 | mismatch 数、RNA bulge nt 数和 DNA bulge nt 数之和上限 |
| `max_rna_bulge_nt` | `1` | 非负整数 | guide 一侧允许的未配对碱基数上限 |
| `max_dna_bulge_nt` | `1` | 非负整数 | target DNA 一侧允许的未配对碱基数上限 |
| `max_total_bulge_nt` | `1` | 非负整数 | 两类 bulge 的合计上限 |
| `use_seed_filter` | `True` | `bool` | 是否先使用 short segment index 筛选候选位点 |

默认情况下允许：

- 最多 3 个 mismatch；
- 或 mismatch 与 1 nt RNA/DNA bulge 的组合，但总编辑距离不超过 3；
- 每个 guide-PAM 物理位点输出搜索限制内的全部 alignment。

搜索端只负责比对，不计算 CFD、不选择最佳 hit。输出按编辑距离、bulge 数、末端 gap 数及事件位置稳定排序；这个顺序仅用于展示。评分端逐条计算 CFD 后，对同一 `guide_id + physical_site_id` 选择最高分。

## 2. 输入格式

### 2.1 `genes`

`genes` 是可迭代的参考 DNA 记录集合。每条记录代表一段连续 DNA：

```python
genes = [
    {
        "reference_id": "human_TP53_region",
        "species": "human",
        "gene": "TP53",
        "orthogroup_id": "OG_TP53",
        "sequence": "ACGT...",
        "assembly_or_source": "synthetic_v1",
        "coordinate_system": "reference_fragment",
        "annotation_complete": True,
        "transcripts": [
            {
                "transcript_id": "human_TP53_tx1",
                "strand": "+",
                "exons": [(0, 100), (150, 250)],
                "cds": [(20, 100), (150, 230)],
            }
        ],
    }
]
```

顶层字段：

| 字段 | 必需 | 类型 | 含义 |
|---|---|---|---|
| `reference_id` | 否 | `str` | 参考片段唯一 ID；缺省时依输入顺序生成 `ref_1`、`ref_2` |
| `species` | 是 | `str` | 物种 ID |
| `gene` | 是 | `str` | 基因 ID |
| `sequence` | 是 | `str` | 连续 DNA，只允许大写 `A/C/G/T` |
| `transcripts` | 否 | `list[dict]` | 转录本、外显子和 CDS 注释；缺省时位点注释为空 |
| `orthogroup_id` | 否 | `str` | 下游评分使用的同源组 ID，缺省输出为空字符串 |
| `assembly_or_source` | 否 | `str` | 数据来源，缺省为 `unspecified` |
| `coordinate_system` | 否 | `str` | 坐标来源说明，缺省为 `reference_fragment` |
| `annotation_complete` | 否 | `bool` | 注释是否完整；缺省值为是否提供了 `transcripts` |

要求：

- `reference_id` 必须唯一且为非空字符串；
- `sequence` 只能包含大写 `A/C/G/T`；
- 所有输入参考都会进入主索引，包括非目标基因和非目标物种；
- 只有目标物种目标基因中的 PAM 位点会生成 candidate。

### 2.2 `transcripts`

每条转录本记录：

```python
{
    "transcript_id": "tx1",
    "strand": "+",
    "exons": [(0, 100), (150, 250)],
    "cds": [(20, 100), (150, 230)],
}
```

| 字段 | 必需 | 含义 |
|---|---|---|
| `transcript_id` | 是 | 转录本 ID |
| `strand` | 是 | 转录方向，`+` 或 `-` |
| `exons` | 是 | 至少一个外显子区间 |
| `cds` | 否 | CDS 区间；缺失或 `None` 表示编码注释未知，`[]` 表示明确的非编码转录本 |

注释坐标必须是整数、位于参考序列内且同类区间不能重叠。CDS 必须完整位于该转录本外显子内。

### 2.3 坐标约定

所有输入和输出 DNA 坐标均为：

```text
0-based, half-open: [start, end)
```

例如 `(10, 30)` 覆盖 20 nt，即坐标 10 至 29。

负链位点的 `target_seq` 和 PAM 会转换成统一的：

```text
5′-target-PAM-3′
```

但 `start/end` 仍是原输入参考 DNA 上的坐标，并保持 `start < end`。

### 2.4 `wanted_species`

目标物种集合或其他可迭代对象：

```python
wanted_species = {"human", "mouse"}
```

至少包含一个物种。

### 2.5 `target_genes_by_species`

目标物种到目标基因列表的映射：

```python
target_genes_by_species = {
    "human": ["TP53"],
    "mouse": ["Trp53"],
}
```

每个 `wanted_species` 都必须提供非空的 `list`、`tuple` 或 `set`。当前 candidate 的选择依据是物种和基因 ID，尚未限定必须完整位于 CDS。

## 3. Build 阶段输出

```python
index, candidates = searcher.build(...)
```

### 3.1 `index`

主索引使用完整 20 nt 字符串作为键：

```python
{
    "ACGTACGTACGTACGTACGT": [
        {
            "sequence": "ACGTACGTACGTACGTACGT",
            "pam": "AGG",
            "strand": "+",
            "start": 10,
            "end": 30,
            "pam_start": 30,
            "pam_end": 33,
            "context_sequence": "...",
            "context_start": 9,
            "context_end": 30,
            "context_complete": True,
            "annotations": [...],
            "species": "human",
            "gene": "TP53",
            "reference_id": "human_TP53_region",
            "reference_info": {...},
        }
    ]
}
```

相同 20 nt 在不同物种、基因或坐标的每次出现都保存在同一键的列表中。

### 3.2 `candidates`

相同 20 nt 只生成一个 candidate：

```python
[
    {
        "guide_id": "g1",
        "guide_seq": "ACGTACGTACGTACGTACGT",
    }
]
```

`guide_id` 根据排序后的 candidate 序列稳定生成。

## 4. 最终输出

`run()` 或 `search()` 返回：

```python
{
    "guides": [...],
    "hits": [...],
    "references": [...],
    "search_meta": {...},
}
```

此外：

- `searcher.pam_20nt_index` 是 **20-nt PAM index**，以完整的 20 nt 为键。`searcher.index` 仍可作为兼容别名。
- `searcher.candidates`：生成的候选；
- `searcher.raw_results`：格式化前按 PAM 位点组织的内部结果；
- `searcher.results`：最终返回结果。

**short segment index** 在近似搜索时按需构建。它以片段编号和短序列为键，返回位点在 20-nt PAM index 中的位置。

### 4.1 `guides`

包含全部候选，包括零命中候选：

```python
{
    "guide_id": "g1",
    "guide_seq": "ACGTACGTACGTACGTACGT",
}
```

### 4.2 `hits`

每条记录表示一个 guide 在一个物理 PAM 位点上的一种 alignment。同一位点可以有多条记录，以 `alignment_id` 区分：

```python
{
    "guide_id": "g1",
    "alignment_id": "g1:human_background_region:+:30:33:a1",
    "reference_id": "human_background_region",
    "start": 10,
    "end": 30,
    "strand": "+",
    "target_seq": "ACGTACGTACGTACGTACGA",
    "pam": "AGG",
    "mismatch_count": 1,
    "mismatch_positions": [20],
    "mismatch_types": ["T>A"],
    "mismatch_details": [
        {
            "type": "substitution",
            "guide_position": 20,
            "target_position": 20,
            "guide_base": "T",
            "target_base": "A",
            "substitution": "T>A",
        }
    ],
    "physical_site_id": "human_background_region:+:30:33",
    "species_id": "human",
    "gene_id": "BACKGROUND1",
    "pam_start": 30,
    "pam_end": 33,
    "context_complete": True,
    "edit_distance": 1,
    "rna_bulge_nt": 0,
    "dna_bulge_nt": 0,
    "gaps": [],
    "annotations": [...],
}
```

字段说明：

| 字段 | 含义 |
|---|---|
| `guide_id` | 对应 `guides` 中的候选 ID |
| `alignment_id` | 同一 guide、PAM 位点下某一种比对方案的唯一 ID |
| `guide_alignment`, `target_alignment` | 搜索端生成的带 `-` 对齐字符串；评分端不再重新对齐 |
| `reference_id` | 命中参考片段 ID |
| `start`, `end` | 实际参与 alignment 的 target 在原参考上的坐标 |
| `strand` | PAM 位点方向，`+` 或 `-` |
| `target_seq` | 统一到 `5′-target-PAM-3′` 方向的 target DNA |
| `pam` | 同方向的 3 nt PAM |
| `mismatch_count` | substitution 数量 |
| `mismatch_positions` | mismatch 在 guide 上的位置，1-based，从 guide 5′ 端计数 |
| `mismatch_types` | `guide_base>target_base` 形式的 substitution 类型 |
| `mismatch_details` | 每个 mismatch 的完整类型、位置和碱基 |
| `physical_site_id` | `reference_id:strand:pam_start:pam_end` |
| `species_id`, `gene_id` | 位点所属物种和基因 |
| `pam_start`, `pam_end` | PAM 在原参考上的坐标 |
| `context_complete` | 建索引时是否取得搜索参数要求的完整扩展上下文 |
| `edit_distance` | `mismatch_count + rna_bulge_nt + dna_bulge_nt` |
| `rna_bulge_nt` | guide 一侧未配对碱基数 |
| `dna_bulge_nt` | target DNA 一侧未配对碱基数 |
| `gaps` | bulge 的类型、序列和坐标详情 |
| `annotations` | 实际 target 和 PAM 的转录本区域注释 |

当允许 1 nt bulge 时，`target_seq` 长度和 `end-start` 可能为：

| Target 长度 | 解释 |
|---:|---|
| 19 | 可能包含 1 nt RNA bulge |
| 20 | 等长 alignment |
| 21 | 可能包含 1 nt DNA bulge |

#### `mismatch_details`

```python
{
    "type": "substitution",
    "guide_position": 20,
    "target_position": 20,
    "guide_base": "T",
    "target_base": "A",
    "substitution": "T>A",
}
```

`guide_position` 和 `target_position` 均为 alignment 序列方向上的 1-based 位置。

#### `gaps`

```python
{
    "type": "dna_bulge",
    "length": 1,
    "sequence": "A",
    "guide_start": 10,
    "guide_end": 10,
    "target_start": 10,
    "target_end": 11,
    "alignment_start": 10,
    "alignment_end": 11,
    "is_terminal": False,
}
```

Gap 坐标为 0-based、half-open。`type` 为 `rna_bulge` 或 `dna_bulge`。

#### `annotations`

每个转录本单独记录：

```python
{
    "transcript_id": "tx1",
    "transcript_strand": "+",
    "target": {
        "exons": [...],
        "introns": [...],
        "cds_nt": 20,
        "utr5_nt": 0,
        "utr3_nt": 0,
        "noncoding_exon_nt": 0,
        "intron_nt": 0,
        "unknown_nt": 0,
        "outside_transcript_nt": 0,
        "crosses_exon_intron": False,
        "crosses_cds_utr": False,
    },
    "pam": {...},
}
```

### 4.3 `references`

每条输入参考对应一条记录：

```python
{
    "reference_id": "human_TP53_region",
    "species_id": "human",
    "sequence_length": 96,
    "gene_id": "TP53",
    "orthogroup_id": "OG_TP53",
    "assembly_or_source": "synthetic_v1",
    "coordinate_system": "reference_fragment",
    "annotation_complete": True,
}
```

### 4.4 `search_meta`

```python
{
    "schema_version": "1.2",
    "nuclease": "SpCas9",
    "spacer_length": 20,
    "pam_rule": "NGG",
    "max_mismatches": 3,
    "max_edit_distance": 3,
    "max_rna_bulge_nt": 1,
    "max_dna_bulge_nt": 1,
    "max_total_bulge_nt": 1,
    "distance_model": "edit_distance_with_bulges",
    "max_bulges": 1,
    "allow_indels": True,
    "alignment_selection": "all_within_search_limits",
    "both_strands": True,
    "coordinate_convention": "0-based-half-open",
    "mismatch_position_convention": "1-based-guide-5prime-to-3prime",
    "search_complete": True,
    "hits_truncated": False,
    "use_seed_filter": True,
    "species_status": [...],
}
```

注意：当前 `max_mismatches` 为兼容下游字段而输出，其值等于 `max_edit_distance`；实际搜索限制以 `max_edit_distance` 和各 bulge 参数共同决定。

每个物种的状态记录：

```python
{
    "species_id": "human",
    "target_data_status": "available",
    "background_status": "provided_regions_only",
    "background_reference_ids": [
        "human_TP53_region",
        "human_background_region",
    ],
    "search_status": "complete",
    "annotation_status": "adequate",
}
```

`provided_regions_only` 表示搜索范围仅限实际传入的参考片段，不表示已经完成全基因组脱靶搜索。

## 5. 与评分模块衔接

`CandidateSearcher.run()` 返回的 bundle 可以直接传给 `GuideScorer.run()`。搜索包不导入评分包，评分包也不导入搜索包，双方通过普通字典和列表衔接。

- `mismatch_details` 保留实际 guide 位置、guide 碱基和同方向 target 碱基；评分端负责转换 CFD 查表的 RNA/配对 DNA 字母。
- `gaps` 保留 bulge 类型、序列和原始坐标；评分端负责查对应 bulge 系数。
- `guide_alignment` 和 `target_alignment` 由搜索端生成，评分端不重新计算 alignment。
- 同一 `guide_id + physical_site_id` 的全部方案先算 CFD，再选最高分进入 CTSI；不同物理位点各自保留。
- 搜索范围由 `max_edit_distance` 和 bulge 参数限定。搜索端不会因为下游系数缺失而隐藏某个方案；评分端须明确报告这类记录。
- 本次评分衔接支持无 gap 或最多一个 1 nt bulge。搜索器参数仍可调整，但多 bulge 评分需要另外的实验系数和评分模型。
