# Project 13 搜索与评分合并版 v1.7.0

本版以两套独立模块完成完整流程。**搜索负责产生所有比对方案；评分负责查表、逐条计算 CFD、同一 PAM 选优、计算 CTSI 和 F。**

```text
genes + task
    │
    ▼
CandidateSearcher                         Project13_searching/
候选 gRNA → PAM 搜索 → 所有允许的 alignment
    │
    │ 普通字典 bundle / bundle.json
    ▼
GuideScorer                               project13/scoring/
每条 alignment 查表算 CFD
    → 同一 gRNA / 物种 / PAM 取最高可计算 CFD
    → 按物种汇总并计算 C、T、S、I
    → 计算 F → 排名 → 输出
```

## 1. 直接运行

Python 3.10 以上，无第三方运行依赖。在本目录执行：

```powershell
python run_project.py --genes examples/genes.json --task examples/task.json --output-dir output
```

`genes.json` 是参考序列记录列表，完整字段说明见 [搜索端说明](Project13_searching/README.md)。`task.json` 指定 wanted / unwanted 物种，以及每个物种的目标基因 ID。示例全部是人工序列，供验证接口使用。

输出：

```text
output/
├── bundle.json               搜索原始结果，含所有 alignment
└── scoring/
    ├── scored_hits.tsv       所有方案的 CFD 和选中标记
    ├── species_scores.tsv    每个 guide 在每个物种中的统计
    ├── ranked_guides.tsv     C、T、S、I、F、排名与完整性标记
    └── scoring_run.json      参数、位点数和缺系数情况
```

对已有搜索结果单独评分：

```powershell
python -m project13.scoring.cli --search-dir output/bundle.json --target-definition examples/task.json --output-dir scoring_only
```

`--search-dir` 也接受含 `bundle.json` 的目录，或含 `guides.tsv`、`hits.tsv`、`references.tsv`、`search_meta.json` 的目录。TSV 内的 `mismatch_details`、`gaps`、`annotations` 必须是 JSON 数组字符串。旧版只记录 target 序列、没有比对差异的 TSV 不属于本版接口。

## 2. 用两个类连接

```python
from Project13_searching import CandidateSearcher
from project13.scoring import GuideScorer

# 第一部分：只做搜索和比对。
bundle = CandidateSearcher().run(
    genes=genes,
    wanted_species=task["wanted_species"],
    target_genes_by_species=task["target_gene_ids_by_species"],
)

# 连接点：不重新比对，直接传 bundle。
result = GuideScorer().run(bundle, task, output_dir="scoring_output")

result.alignments       # 全部已计算/标记缺系数的方案
result.sites            # 每个物理 PAM 选出的一个可评分方案
result.species_scores   # 物种内汇总
result.guides           # 按 F 排列的结果
```

搜索不导入评分模块；评分不导入搜索模块。最外层 `run_project.py` 只连接这两个类。

## 3. 两部分交接什么

`bundle` 包含 `guides`、`hits`、`references`、`search_meta` 四项。一个 hit 表示**一个 PAM 位点的一种比对方案**，同一位点可有多行。

| 字段 | 用途 |
|---|---|
| `guide_id` | 对应哪条候选 gRNA |
| `physical_site_id` | 同一参考、方向、PAM 坐标组成的位点 ID；用于合并方案 |
| `alignment_id` | 区分同一位点的不同方案 |
| `reference_id` | 关联参考片段的物种、基因信息 |
| `start/end/strand`、`target_seq/pam` | 该方案在参考片段上的位置和统一方向的序列 |
| `mismatch_details` | 直接提供 guide 位置及 guide / target 碱基 |
| `gaps` | 直接提供 bulge 类型、位置和未配对碱基 |
| `guide_alignment/target_alignment` | 搜索端生成的带 gap 字符串，供展示 |
| `annotations` | 搜索产生的转录本区域注释，原样保留在评分输出中 |

因此，评分端没有 `alignment.py`，也不再从两条序列推导错配位置。

**选优单位是 PAM 物理位点，而非整个基因。** 同一基因有两个不同 PAM，两个位点分别选优后均可进入求和。同一 PAM 的十种比对方案只贡献一次。

## 4. 评分规则

1. 对每个 alignment，以 PAM 系数乘全部错配系数；有单个 1 nt bulge 时再乘 bulge 系数。
2. 按 `(guide_id, species_id, physical_site_id)` 分组，取最高可计算 CFD。分数相同优先无 gap，再优先更少错配；仍相同沿搜索的稳定顺序。
3. 根据选中 hit 所属物种、基因分为 T / S / I 的贡献，再在物种内求和。
4. 计算物种平均、最终 F 和降序排名。

设目标物种集合为 W，非目标物种集合为 U：

\[
C=c_W(1-c_U),\qquad
T=\frac{\sum_{s\in W}\sum_{h\in\text{目标基因位点}}CFD_h}{|W|}
\]

\[
S=\frac{\sum_{s\in U}\sum_{h\in\text{目标基因位点}}CFD_h}{|U|},\qquad
I=\frac{\sum_{s\in W\cup U}\sum_{h\in\text{非目标基因位点}}CFD_h}{|W|+|U|}
\]

\[
F=\frac{C\times T}{(1+S/s_0)(1+I/i_0)},\qquad s_0=i_0=1
\]

`cW/cU` 仍按**目标基因中存在无 mismatch、无 bulge 的匹配位点**计算。CFD 高不等于完美匹配。T/S/I 直接使用 CFD，不做平方或其他 transform；零命中物种仍计入分母。

基因角色优先由 `target_gene_ids_by_species` 明确指定；没有提供某物种的基因列表时才尝试按 `target_orthogroup` 推导。当前搜索输入每条参考片段标注一个基因。转录本/CDS 信息保留作解释，本版不额外施加外显子位置权重。并列 F 使用竞赛排名，例如 1、2、2、4。

## 5. Bulge 系数的实际范围

当前合并评分流程使用固定 20 nt guide，最多一个 1 nt bulge。**联合运行时请保持 `max_total_bulge_nt` 为 0 或 1。** 搜索算法本身可枚举更大的限制，评分端当前没有多 bulge 模型。

原系数表位置 `q` 为 2–20。沿现有的 PAM 距离映射：

| 类型 | 从搜索字段得到项目位置 p | 查表位置 q | 当前可查的 p |
|---|---|---|---|
| RNA bulge | `guide_start + 1` | `p + 1` | 1–19 |
| DNA bulge | `target_start + 1` | `p - 1` | 3–21 |

因此 RNA p20、DNA p1/p2 没有系数。搜索保留这些方案；评分输出 `cfd=NA`、`cfd_status=unsupported_bulge`，不会填成 0 或 1。

**本版从有系数的方案中选最大值。** 只要相关物种中存在缺系数方案，受影响 guide 的 `cfd_complete=false`、`ranking_status=partial_cfd`，运行状态也标为 `partial_cfd`。如果某个位点全都缺系数，该位点不进入本次数值汇总；其贡献未知。由此得到的 F 和排名仅代表可评分范围，不能声称是包含未知方案的完整最大值或完整风险。

搜索结果 `search_complete` 指搜索空间内已完成枚举，与 CFD 系数是否齐全是两件事。搜索限于输入参考片段，并沿原搜索代码只建立具有完整 20 nt 空间的 PAM 索引。

Mismatch/PAM 数据和单 bulge 数据来源见 `project13/data/cfd/` 的两个 manifest。固定 guide 的位置转移、bulge 与 mismatch/PAM 相乘，以及 CTSI/F 均属于项目建模；F 不是经过实验校准的编辑概率。

## 6. 主要文件

| 文件 | 职责 |
|---|---|
| `Project13_searching/aligner.py` | 枚举全部允许的比对方案，生成错配、gap 和展示序列 |
| `Project13_searching/search_output.py` | 整理交给评分的统一数据 |
| `project13/scoring/cfd.py`、`bulge.py` | 读系数表并计算单条方案的 CFD |
| `project13/scoring/pipeline.py` | 逐条评分、同 PAM 选优，串起后续计算 |
| `project13/scoring/classification.py`、`numeric.py` | 判断 T/S/I 角色，汇总 CTSI、F 和排名 |
| `project13/scoring/validation.py` | 简单字段转换和 gap 坐标映射；不再重新比对 |
| `project13/scoring/guide_scorer.py` | 评分的用户类入口 |
| `project13/scoring/io.py`、`cli.py` | 文件读写与命令行入口 |

测试：

```powershell
python -B -m unittest discover -s tests -v
```
