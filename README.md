<h1 align="center">
  <img src="assets/phyloguide-logo.png" alt="PhyloGuide" width="520">
</h1>

<p align="center"><strong>Project 13 · 跨物种 gRNA 搜索与排名</strong></p>

给定参考 DNA、目标物种与基因，找出候选 gRNA 在哪些位置匹配，再根据目标覆盖和非目标匹配风险对候选排序。

[快速开始](#1-直接运行) · [算法流程](#算法流程) · [真实案例](#真实案例) · [Alignment benchmark](#7-alignment-benchmark) · [Scoring benchmark](#8-scoring-benchmark)

## 真实案例

**在黑猩猩和倭黑猩猩中寻找共同覆盖 HBB 的候选。** 从这两个物种的 HBB 选出 48 条候选，在 Ensembl 116 提供的六种类人猿的 HBB、HBD 和 HPRT1 中查找匹配，共搜索 18 个基因区域。

| 查询规模 | 位点召回率 | 整批运行时间中位数 |
| :--- | :--- | :--- |
| **48** 条候选 · **18** 个基因区域 | **100%** · 找回穷举确认的 **788** 个 PAM 位点 | **1.38 s** 项目索引 · **56.10 s** 穷举 · **40.5×** 加速 |

![六种类人猿的物种树和参考基因区域，以及四种搜索方法的总用时、峰值内存和 PAM 位点召回率](benchmark_figures/real_data_benchmark.png)

A、B 中的橙色标出目标物种及其 HBB。C–E 比较整批搜索的用时、峰值内存和位点召回率。项目索引与穷举在三次运行中的完整匹配结果均一致。 [SVG 矢量图](benchmark_figures/real_data_benchmark.svg) · [实验设置与复现](#7-alignment-benchmark)

## 算法流程

| 步骤 | 做什么 | 模块 |
| :--- | :--- | :--- |
| 1. 准备数据 | 生成模拟参考序列、物种树和目标范围，也可以直接使用已有输入。 | [数据生成](Project13_generating/README.md) |
| 2. 提取候选并搜索 | 从目标区域提取 NGG 邻近的 20 nt 候选。对参考库的 PAM 位点建索引，用短片段缩小范围，再验证完整比对，保留物种、基因、坐标及比对信息。 | [搜索](Project13_searching/README.md) |
| 3. 评分与排名 | 汇总目标覆盖与非目标匹配风险，输出候选排名。 | [评分规则](#4-评分规则) |

`PhyloGuide` 串联这三步。Benchmark 可独立运行，用于对比搜索阶段的用时、峰值内存和 PAM 位点召回率。 [模拟实验总图](benchmark_figures/benchmark.png)

## 1. 直接运行

Python 3.10 以上。生成、搜索和评分的主流程无第三方运行依赖；benchmark 的 Python 依赖和第三方工具见第 7 节。在仓库根目录执行完整流程：

```powershell
python -m PhyloGuide generate --preset v0 --seed 13 --out generated_data
python -m PhyloGuide run --dataset generated_data --scope wanted --out output
```

运行结束后打开 `output/coverage/coverage.html`，可切换全部候选，在树上查看目标匹配、T/S 位点 CFD 总和、其他基因命中及 I 位点 CFD 总和，也可下载当前候选的 SVG。页面离线可用，不增加第三方依赖。树图仅表示拓扑，枝长不按比例绘制。

### 使用已有数据

已有生成数据时，从搜索开始。

```powershell
python -m PhyloGuide run --dataset generated_data --scope wanted_near --out output_near
```

也可使用自备的搜索输入，将下列路径替换为实际文件：

```powershell
python -m PhyloGuide search --fasta path/to/sequences.fasta --refs path/to/refs.tsv --task path/to/task.json --out search_output
python -m PhyloGuide score --search-dir search_output --task path/to/task.json --out scoring_output
```

`sequences.fasta` 提供参考序列，`refs.tsv` 提供物种、基因和参考片段元数据。`task.json` 指定 wanted / unwanted 物种，以及每个物种的目标基因 ID。

### 运行时设置评分参数

运行时可直接指定评分参数，无需配置文件：

```powershell
python -m PhyloGuide run --dataset generated_data --scope wanted --s0 2 --i0 0.5 --out output
```

`--s0` 和 `--i0` 均默认为 `1`，应使用正数，可用于 `run` 或 `score`。两者对本次所有候选统一生效，只改变 F 和排名，不改变 CFD 或 CTSI；数值越大，对相应 S 或 I 风险的惩罚越弱。实际使用值会写入 `scoring/scoring_run.json` 和 `scoring/ranked_guides.tsv`。如果同时提供 `--scoring-config`，显式给出的 `--s0` 或 `--i0` 会覆盖配置文件中的对应值。

### 输出文件

```text
output/
├── genes.json                转换后的搜索输入
├── task.json                 本次 scope 对应的评分任务
├── tree.nwk                  本次使用的物种树
├── bundle.json               搜索原始结果，含所有 alignment
├── scoring/
│   ├── scored_hits.tsv       可评分方案的 CFD 和选中标记
│   ├── skipped_hits.tsv      缺系数方案，CFD 留空且不参与汇总
│   ├── species_scores.tsv    每个 guide 在每个物种中的统计
│   ├── ranked_guides.tsv     C、T、S、I、F、排名与完整性标记
│   └── scoring_run.json      参数、位点数和缺系数情况
└── coverage/
    ├── coverage.html         全部候选的离线可切换树图
    ├── top_guide.svg         排名第一条候选的静态矢量图
    └── species_coverage.tsv  每条候选、每个物种的覆盖与风险数据
```

### 对已有搜索结果单独评分

```powershell
python -m PhyloGuide score --search-dir output/bundle.json --task output/task.json --out scoring_only
```

`--search-dir` 也接受含 `bundle.json` 的目录，或含 `guides.tsv`、`hits.tsv`、`references.tsv`、`search_meta.json` 的目录。TSV 内的 `mismatch_details`、`gaps`、`annotations` 必须是 JSON 数组字符串。旧版只记录 target 序列、没有比对差异的 TSV 不属于本版接口。

## 2. 生成、搜索与评分的独立入口

单独生成数据，不运行搜索和评分：

```powershell
python -m PhyloGuide generate --preset v0 --seed 13 --out generated_data/v0
```

也可以通过类运行：

```python
from Project13_generating import DatasetGenerator

DatasetGenerator(preset="v0", seed=13).run("generated_data/v0")
```

三个模块都可以直接使用 Python API；`PhyloGuide` 负责文件转换和统一调用：

```python
from PhyloGuide import score, search
from PhyloGuide.pipeline import load_generated_inputs

dataset = "generated_data/v0"
_, task = load_generated_inputs(dataset, scope="wanted", stream=True)
bundle = search(
    f"{dataset}/sequences.fasta",
    f"{dataset}/refs.tsv",
    task,
    output_dir="search_output",
)
result = score(bundle, task, output_dir="scoring_output")

result.alignments       # 全部已计算/标记缺系数的方案
result.sites            # 每个物理 PAM 选出的一个可评分方案
result.species_scores   # 物种内汇总
result.guides           # 按 F 排列的结果
```

生成、搜索、评分三个模块均不导入另外两个模块，内部只提供 Python API。最外层 `PhyloGuide` 负责连接三个公开入口并提供项目唯一的 CLI；benchmark 保留各自的独立入口。

数据交接和生成器的其他功能见 [生成端说明](Project13_generating/README.md)。

## 3. 交接什么

生成端输出 `sequences.fasta`、`refs.tsv`、`tree.nwk`、`config.json` 等文件。`PhyloGuide.pipeline.load_generated_inputs()` 读取 FASTA、参考注释和配置：每条外显子作为一个独立参考片段，覆盖片段的区间标为 exon/CDS；不会拼接外显子而制造人工接头。原始外显子序号和 CDS 累计偏移仍保留在 `refs.tsv`。`tree.nwk` 仅用于绘制结果树图。

`--scope` 从 `config.scopes` 读取 wanted 物种；参考库中的其余物种组成 unwanted。两组所有物种的目标基因均使用配置中的 `target_gene`。树用于展示候选覆盖，不改变物种分组、CFD、CTSI 或 F。

树图用红色枝条和物种标签标出 wanted，并将 Rank 1 标红，其余使用黑色线条和文字。Exact target 对应覆盖判定；Mismatch / bulge 表示选中的非完美目标命中，CFD=0 的命中也保留。缺 CFD 系数时显示 Partial；No target hit 只指输入片段和搜索限制内无目标命中。图中 T/S、I 是物种内位点和，最终评分仍按物种数求平均。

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

因此 RNA p20、DNA p1/p2 没有系数。搜索保留这些方案；评分查不到 bulge 系数时立即返回空值，不再计算该方案的错配乘积，不参与同 PAM 选优或 CTSI/F 汇总。`scored_hits.tsv` 仅包含可评分方案；被跳过的方案写入 `skipped_hits.tsv`，`cfd` 和 `bulge_factor` 留空，`cfd_status=unsupported_bulge`，不会填成 0 或 1。

**本版从有系数的方案中选最大值，不删除 guide。** `ranked_guides.tsv` 不再输出 `cfd_complete` 或 `ranking_status`。相关物种中存在缺系数方案时，`scoring_run.json` 的运行状态仍标为 `partial_cfd`。如果某个位点全都缺系数，该位点不进入本次数值汇总；其贡献未知。由此得到的 F 和排名仅代表可评分范围，不能声称是包含未知方案的完整最大值或完整风险。

搜索结果 `search_complete` 指搜索空间内已完成枚举，与 CFD 系数是否齐全是两件事。搜索限于输入参考片段，并沿原搜索代码只建立具有完整 20 nt 空间的 PAM 索引。

Mismatch/PAM 数据和单 bulge 数据来源见 `Project13_scoring/data/cfd/` 的两个 manifest。固定 guide 的位置转移、bulge 与 mismatch/PAM 相乘，以及 CTSI/F 均属于项目建模；F 不是经过实验校准的编辑概率。

## 6. 主要文件

<details>
<summary>展开完整仓库目录</summary>

```text
bmi3_ica_project13/
├── README.md                         # 项目说明、依赖与运行方式
├── PhyloGuide/                       # 统一 Python API 和命令行入口
│   ├── __main__.py                  # python -m PhyloGuide 入口
│   ├── api.py                       # 项目统一 Python API
│   ├── cli.py                       # 项目唯一 CLI 解析层
│   └── pipeline.py                  # 模块间文件格式转换
├── demo/                             # CLI 和 Python API 示例
│   ├── PhyloGuide_cli_demo.ps1
│   └── PhyloGuide_python_demo.ipynb
├── Project13_generating/             # 数据生成
│   ├── generator.py                  # DatasetGenerator 入口
│   ├── dataset.py、sweep.py           # 数据集构建与参数 sweep API
│   ├── config.py                     # 参数和预设
│   ├── evolve.py、scenarios.py        # 演化和模拟场景
│   ├── tree.py、regions.py、sites.py  # 物种树、区域和位点
│   ├── refscan/                      # 可选参考扫描与自检
│   └── README.md                     # 生成端详细说明
├── Project13_searching/              # 候选生成、索引与搜索
│   ├── candidate_searcher.py         # CandidateSearcher 入口
│   ├── candidate_builder.py          # PAM、候选和索引构建
│   ├── aligner.py                    # 编辑距离与 bulge 比对
│   ├── search_output.py              # 整理搜索结果
│   └── README.md                     # 搜索端详细说明
├── Project13_scoring/                # CFD、物种统计与 guide 排名
│   ├── guide_scorer.py               # GuideScorer 入口
│   ├── pipeline.py                   # 评分流程与同 PAM 选优
│   ├── cfd.py、bulge.py              # 单条比对方案评分
│   ├── classification.py、numeric.py # CTSI、F 与排名计算
│   ├── models.py、validation.py      # 数据模型与字段处理
│   ├── io.py                         # 评分文件读写
│   └── data/                        # 评分系数及来源
├── Project13_benchmark_alignment/              # 独立 alignment benchmark
│   ├── __init__.py、__main__.py      # Python 接口与命令行入口
│   ├── benchmark_runner.py           # 实验调度、内存监测与结果保存
│   ├── config.py                     # 路径、重复次数与超时
│   ├── worker.py                     # 在新进程中执行单种方法
│   ├── simulation.py                 # 模拟输入和七组参数实验
│   ├── realdata.py                   # 真实输入与位点分类统计
│   ├── utils.py                      # 文件读写、哈希和统计汇总
│   ├── adapters/                     # 第三方调用与结果标准化
│   │   ├── blast.py
│   │   ├── swoffinder.py
│   │   └── normalize.py
│   ├── plots/                        # 从最终 CSV 绘图
│   │   ├── simulation.py
│   │   └── realdata.py
│   ├── data/                         # 冻结输入与数据来源
│   │   ├── simulation/
│   │   ├── real/
│   │   └── published/              # 公布的绘图 CSV
│   ├── results/<label>/              # 本地实验结果，不提交 Git
│   │   ├── simulation.csv            # 模拟实验的唯一结果文件
│   │   └── real.csv                  # 真实实验的唯一结果文件
│   └── tools/                        # 本地 SWOffinder、BLAST，不提交 Git
├── Project13_benchmark_scoring/      # 评分实验一与实验三
│   ├── __main__.py                   # 实验一及实验三的运行/绘图入口
│   ├── benchmark.py、metrics.py      # 调用生产 CFD、AUROC/AP 和组 bootstrap
│   ├── plot.py                       # 从位点 CSV 重绘 ROC/PR
│   ├── data/published/               # 必要序列、实验标签、评分与指标
│   ├── data/sources.json             # 原始来源、字段映射和 SHA256
│   ├── synthetic_control/            # 实验三：八情境×十二级、参数分析与图
│   └── results/<label>/              # 本地复算结果，不提交 Git
├── benchmark_figures/                # 公布的 benchmark 图
│   ├── benchmark.png                 # 模拟实验图
│   ├── real_data_benchmark.png / .svg # 真实案例图
│   └── scoring_benchmark1.png / .svg  # CFD 脱靶检测 ROC/PR
├── tests/                           # 原有生成器及流程测试
├── 版本更新说明_v1.7.0.md
└── 版本更新说明_v1.8.0.md
```

树中合写的文件名表示同目录下的独立文件，省略了部分辅助文件和 `__init__.py`。`results/<label>/` 展示新运行的输出格式；现有 `baseline/` 还保留早期历史目录。`.venv/`、`__pycache__/` 和 `*.egg-info/` 是本地环境、缓存或安装生成信息，已加入 Git 忽略规则。

Alignment benchmark 每套实验只保存一个最终 CSV，绘图另行执行。CSV 位于 `Project13_benchmark_alignment/results/<label>/`，图片默认位于根目录 `benchmark_figures/`；第三方工具安装、实验设计及命令见[第 7 节](#7-alignment-benchmark)。评分实验一、三的文件与运行方式见[第 8 节](#8-scoring-benchmark)。

</details>

| 文件 | 职责 |
|---|---|
| `Project13_generating/generator.py` | 生成器的类入口，调用原有生成算法 |
| `Project13_generating/config.py`、`evolve.py`、`scenarios.py` | 原包的参数、演化与受控相似拷贝生成 |
| `Project13_generating/refscan/` | 可选的参考扫描、规则标签和自检；搜索/评分不依赖它 |
| `PhyloGuide/api.py` | 统一 Python API，连接生成、搜索和评分模块 |
| `PhyloGuide/cli.py` | 项目唯一命令行入口 |
| `Project13_searching/aligner.py` | 枚举全部允许的比对方案，生成错配、gap 和展示序列 |
| `Project13_searching/search_output.py` | 整理交给评分的统一数据 |
| `Project13_scoring/cfd.py`、`bulge.py` | 读系数表并计算单条方案的 CFD |
| `Project13_scoring/pipeline.py` | 逐条评分、同 PAM 选优，串起后续计算 |
| `Project13_scoring/classification.py`、`numeric.py` | 判断 T/S/I 角色，汇总 CTSI、F 和排名 |
| `Project13_scoring/validation.py` | 简单字段转换和 gap 坐标映射；不再重新比对 |
| `Project13_scoring/guide_scorer.py` | 评分的用户类入口 |
| `Project13_scoring/io.py` | 评分文件读写；命令行统一由 `PhyloGuide` 提供 |
| `Project13_benchmark_alignment/benchmark_runner.py`、`worker.py` | 调度四种搜索方法，在独立进程中测量并保存一个最终 CSV |
| `Project13_benchmark_alignment/simulation.py`、`realdata.py` | 准备两套固定输入，汇总模拟实验和真实案例统计 |
| `Project13_benchmark_alignment/adapters/`、`plots/` | 第三方工具适配，以及从 CSV 生成两张最终图 |

测试：

```powershell
python -B -m unittest discover -s tests -v
```

部分原包测试需要先生成 `out/v0`、`out/v3` 并运行参考扫描和标签。完整验证步骤见生成端说明；已验证 67 项测试全部通过，四套预设的数据指纹与原包一致。

参考扫描与项目搜索采用不同规则：前者使用 PAM 近端 12 nt 完全一致、远端最多 2 个错配，不含 gap；项目搜索使用指定 wanted 物种产生候选，默认允许总编辑距离 3 和单个 1 nt bulge。两套候选数量和 hits 格式可能不同，不能把参考 `hits.tsv` 直接交给评分。Alignment benchmark 使用同一批固定 guide 和参考 DNA 比较四种方法，运行方式和统计口径见第 7 节。

## 7. Alignment benchmark

本节统一说明 `Project13_benchmark_alignment/`。下文单独写出的 `data/`、`results/`、`tools/` 路径均相对于该模块；所有命令从项目根目录执行。

Alignment benchmark 在同一份参考 DNA 和同一批查询上比较穷举、项目索引、SWOffinder 和 BLAST。最终图展示总用时、峰值内存及相对穷举的 PAM 位点召回率。下游评分和候选排名使用独立的评价流程。

测量使用冻结的模拟及真实输入。搜索模块更新后可对同一输入重新计时。公开总图及绘图用 CSV 随仓库提供，可直接查看或重绘。

### 工程结构

```text
Project13_benchmark_alignment/
├── __init__.py             # 对外提供 BenchmarkConfig、BenchmarkRunner
├── __main__.py             # prepare / run / plot 命令行入口
├── config.py               # 路径、种子、重复次数和超时
├── benchmark_runner.py     # 调度四方法、外部监测内存、校验和保存结果
├── worker.py               # 独立进程中实际执行一种方法并计时
├── simulation.py           # 基因结构与原始模拟输入
├── guidance_sweeps.py       # 补充实验输入
├── guidance_results.py      # 合并最终图 B、C 所需的测量
├── realdata.py             # 真实数据准备、坐标/物种树及漏检类别分析
├── utils.py                # 公共 JSON/CSV、哈希、统计汇总和 FASTA 转换
├── adapters/               # BLAST / SWOffinder 调用与输出标准化
├── plots/                  # 最终模拟图、真实案例图
├── data/                   # 冻结输入、真实来源和公布的绘图数据
├── results/                # 本机测量结果
└── tools/                  # 本机第三方工具，不随 Git 提交
```

不修改 generating、searching、scoring 模块。第三方结果仅按共同的 PAM、坐标、编辑规则验收，不用自家比对器补齐漏检。

### 安装与运行

使用 Python 3.10 或更新版本。在仓库根目录用 `requirements-benchmark.txt` 安装 alignment 和 scoring benchmark 的 Python 依赖。只运行主流程时使用 Python 标准库即可。Java、SWOffinder 和 BLAST+ 的版本与安装步骤见本节后文。

本地验证环境使用 Python 3.12.16、Matplotlib 3.11.2、NumPy 2.5.5、pandas 3.1.1、psutil 7.2.2 和 SciPy 1.18.1。依赖文件提供兼容版本范围，pip 会按所用 Python 版本选择可安装的版本。

```bash
# 新环境使用；本机环境已安装依赖
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-benchmark.txt

# 用当前代码重跑模拟实验，保存为一个新版本
.venv/bin/python -m Project13_benchmark_alignment run --suite simulation --label memory_optimized

# 重跑真实数据
.venv/bin/python -m Project13_benchmark_alignment run --suite real --label memory_optimized

# 用新结果更新对应最终图
.venv/bin/python -m Project13_benchmark_alignment plot --suite simulation \
  --results Project13_benchmark_alignment/results/memory_optimized/simulation.csv
.venv/bin/python -m Project13_benchmark_alignment plot --suite real \
  --results Project13_benchmark_alignment/results/memory_optimized/real.csv
```

### 最终图与绘图数据

- [模拟 benchmark 总图](benchmark_figures/benchmark.png)可以直接用于汇报。A 汇总三种参考库规模实验。B 展示 C 中各参数水平的用时和召回率。C 对比八个实验因素，每列三行依次是总用时、峰值内存和位点召回率。
- `data/published/simulation.csv` 提供 A 的规模数据和 B 的 9 kb 基准数据。`data/published/panel_c.csv` 提供 B、C 的 24 个参数水平和四种方法的测量。多个参数水平复用同一个基准条件。
- 真实案例图提供 [PNG 版](benchmark_figures/real_data_benchmark.png)和 [SVG 矢量版](benchmark_figures/real_data_benchmark.svg)。A 是物种树，B 是与物种逐行对应的 18 个基因区域。橙色标出黑猩猩和倭黑猩猩的 HBB。C、D、E 依次展示整批查询的总用时、峰值内存和 PAM 位点召回率。

重绘公布的模拟图只需要 Python 绘图依赖，无需 SWOffinder、BLAST 或工具原始输出。

```bash
.venv/bin/python -m Project13_benchmark_alignment plot --suite simulation
```

`--image` 可指定其他输出位置。测量时建议用 `--label` 区分结果版本。同名结果 CSV 会受覆盖保护。每次测量的临时 FASTA、外部工具输出和索引文件会随临时任务目录清理。

### Python 接口

```python
from Project13_benchmark_alignment import BenchmarkConfig, BenchmarkRunner

runner = BenchmarkRunner(BenchmarkConfig())
results = runner.run(suite="simulation", label="memory_optimized")
runner.plot("simulation", results)
```

`BenchmarkConfig` 可设置数据/结果目录、种子、重复次数、超时、SWOffinder 目录、BLAST bin 目录及 Java 命令。与历史实验一致，默认前四组每方法每输入 1 次；后三组外部工具每输入 3 次、两个 Python 方法 1 次；真实数据各方法 3 次。若要统一重复次数，可同时设置 `repeats`、`external_repeats`。

### 第三方 benchmark 工具安装

`Project13_benchmark_alignment/tools/` 已加入 `.gitignore`，不会随 Git 下载。它只用于本机安装的外部对照工具，不存放自研算法或输入数据。以下命令均从项目根目录执行；已安装工具的电脑无需重新下载。

#### 1. 安装 Java JDK

SWOffinder 需要 Java 和编译器 `javac`。其官方 README 使用 JDK 17 测试；现有 benchmark 使用 OpenJDK **25.0.2**。可从 [Eclipse Temurin](https://adoptium.net/temurin/releases/) 安装对应操作系统/CPU 的 JDK，完成后确认：

```bash
java -version
javac -version
```

如果希望与现有计时结果尽量一致，使用相同 JDK 版本。更换 Java 版本后用新 label 重新测量，不恢复旧运行。

#### 2. 下载并编译 SWOffinder

官方仓库：[OrensteinLab/SWOffinder](https://github.com/OrensteinLab/SWOffinder)。固定到现有测量使用的提交，避免下载新版本改变算法行为：

```bash
mkdir -p Project13_benchmark_alignment/tools
git clone https://github.com/OrensteinLab/SWOffinder.git Project13_benchmark_alignment/tools/SWOffinder
git -C Project13_benchmark_alignment/tools/SWOffinder checkout c35d4183cef2f758fb22c2be66edb6919ea10171
javac -d Project13_benchmark_alignment/tools/SWOffinder/bin Project13_benchmark_alignment/tools/SWOffinder/SmithWatermanOffTarget/*.java

# 检查编译结果和工具入口
java -cp Project13_benchmark_alignment/tools/SWOffinder/bin SmithWatermanOffTarget.SmithWatermanOffTargetSearchAlign --help
```

源码及许可证随官方仓库下载；使用时引用其 [SWOffinder 论文](https://www.sciencedirect.com/science/article/pii/S2589004223026342)。

#### 3. 下载 BLAST+ 2.17.0

官方版本目录：[NCBI BLAST+ 2.17.0](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/)。下载与你的操作系统、CPU 架构一致的文件，不要把 macOS 程序用于 Linux。

本机为 Apple Silicon macOS，下载和解压命令为：

```bash
mkdir -p Project13_benchmark_alignment/tools
curl -fL https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-aarch64-macosx.tar.gz -o /tmp/project13-blast-2.17.0.tar.gz
tar -xzf /tmp/project13-blast-2.17.0.tar.gz -C Project13_benchmark_alignment/tools

# 检查两个实际使用的程序
Project13_benchmark_alignment/tools/ncbi-blast-2.17.0+/bin/blastn -version
Project13_benchmark_alignment/tools/ncbi-blast-2.17.0+/bin/makeblastdb -version
```

其他平台在同一官方目录选取对应安装包：Intel macOS 使用 `x64-macosx`，Linux x86_64 使用 `x64-linux`，Linux ARM64 使用 `aarch64-linux`。若用系统包管理器安装，也应核对实际版本。

按上述目录安装后，benchmark 默认即可找到工具：

```text
Project13_benchmark_alignment/tools/
├── SWOffinder/
│   ├── SmithWatermanOffTarget/    # 官方 Java 源码
│   └── bin/                      # javac 编译输出
└── ncbi-blast-2.17.0+/
    └── bin/
        ├── blastn
        └── makeblastdb
```

#### 4. 工具安装在其他目录时

通过命令行传入实际路径，无需修改源码：

```bash
.venv/bin/python -m Project13_benchmark_alignment run --suite real --label tool_setup_check \
  --swoffinder /absolute/path/to/SWOffinder \
  --blast-bin /absolute/path/to/blast/bin \
  --java /absolute/path/to/jdk/bin/java
```

`--swoffinder` 指向包含 `bin/` 的仓库根目录；`--blast-bin` 指向包含 `blastn` 和 `makeblastdb` 的目录；`--java` 是 Java 可执行文件。对照历史结果时应保持工具版本一致。各方法使用单搜索线程；SW 每批 guide 启动一个新 JVM，BLAST 使用固定 `blastn-short` 配置，不做参数敏感性实验。


### 模拟实验设计

基准参考库含 8 个物种，每个物种包含 1 个目标基因和 2 个背景基因。原始基准的目标基因跨度是 9 kb，查询批次为 24 条。图中各点按种子 13、29、47 汇总，对同一种子的测量先取中位数，再跨种子取中位数。竖线是三个种子中位数的最小值和最大值。

| C 图变量 | 参数水平与控制方式 |
|---|---|
| 基因跨度 | 3、9、21 kb。背景基因长度随目标跨度同比调整 |
| 物种数 | 8、16、32 |
| 数据库大小 | 固定物种数，每物种放入 2、5、10 个背景基因 |
| PAM 频率 | 实测 69、103、144 个位点/kb。保持目标序列、查询及参考长度固定，通过改变模拟背景的 GC 调节频率 |
| 系统发育分化 | 分支长度为基准的 0.5、1、2 倍 |
| 序列保守度 | 受保护的祖先 CDS 比例为 25%、50%、75%，使用独立的受保护区布局 |
| 允许错配数 | 同一份 DNA 和查询，允许 1、2、3 个替换，关闭 gap |
| 非目标命中数 | 同一份 DNA，三批各 8 条查询。按穷举确认的非目标命中数分组，中位数为 29、49、87 |

新补充的 PAM 频率、错配数和非目标命中数实验，都用 3 kb 目标基因跨度。GC 调整也会改变背景序列组成。非目标命中数实验用不同候选组成等长查询批次。每条查询在其他基因或目标范围外物种中匹配到的每个 PAM 位点各计一次。

PAM 位点召回率为找回的穷举位点数除以穷举位点总数。位点由查询 ID、参考记录、链方向和 PAM 坐标共同定义。穷举使用独立比对器，索引使用 DFS，运行器核对完整命中记录。SWOffinder 和 BLAST 的结果按相同搜索规则归一化。用时及峰值进程树 RSS 按方法实测。

### 重新测量并合并模拟图

原始数据在 `data/simulation/`。准备补充实验时会从冻结的 3 kb 输入重新核对分组依据。补充输入和新测量留在本机，公布的 CSV 仍可复现当前图片。

```bash
# 重跑原始规模和参数实验
.venv/bin/python -m Project13_benchmark_alignment run --suite simulation --label updated_base

# 生成并测量补充实验
.venv/bin/python -m Project13_benchmark_alignment.guidance_sweeps
.venv/bin/python -m Project13_benchmark_alignment run --suite simulation \
  --data Project13_benchmark_alignment/data/guidance --label updated_sweeps

# 合并实测结果并输出新版总图
.venv/bin/python -m Project13_benchmark_alignment.guidance_results \
  --base Project13_benchmark_alignment/results/updated_base/simulation.csv \
  --supplement Project13_benchmark_alignment/results/updated_sweeps/simulation.csv
.venv/bin/python -m Project13_benchmark_alignment plot --suite simulation \
  --results Project13_benchmark_alignment/results/updated_base/simulation.csv \
  --panel-c Project13_benchmark_alignment/results/guidance_aligned/panel_c.csv
```

### 真实案例绘图

公布的 `data/published/real.csv` 包含同一份真实输入的 12 次测量，四种方法各运行三次。CSV 还记录位点恢复类别和绘图所用的物种树及基因信息。直接从仓库里的 CSV 重绘时，只需安装绘图依赖。

```bash
.venv/bin/python -m Project13_benchmark_alignment plot --suite real
.venv/bin/python -m Project13_benchmark_alignment plot --suite real \
  --image benchmark_figures/real_data_benchmark.svg
```

用 `--results Project13_benchmark_alignment/results/<label>/real.csv` 可绘制本机重新测量的结果。

### 真实数据

Ensembl release 116 的六种类人猿：黑猩猩、倭黑猩猩、人、大猩猩、苏门答腊猩猩、北白颊长臂猿。每物种 HBB、HBD、HPRT1 三个直系同源基因区域；目标是两种 Pan 的 HBB。猩猩 HBD 的实际注释名称为 GLNA2，保留原名。

18 个生物学位点原跨度 294,764 bp；按连续 ACGT 区间统一排除 378 个 N，实际搜索 294,386 bp。保留内含子，不跨未知区间拼接。物种树采用公开 Ensembl Compara 115 原树的修剪拓扑；图不表示分歧时间。canonical CDS 已与独立 API 序列核对。

主案例固定使用全部 6 个物种 × 3 个直系同源基因组、48 条预设 guide；选择理由是使用全部既定真实参考与最大预设查询批次，不按算法表现挑案例。真实实验不再扫描物种数、背景基因数或 guide 数，这些规律由模拟实验研究。默认每方法运行同一输入 3 次，公开图展示全部测量点和中位数。使用 `--real-repeats 5` 可以在新 label 下统一补测为 5 次，不与旧计时混合。

结果 CSV 还记录两类互斥物理 PAM 位点的找回和漏检数量。`gap_free_possible` 表示穷举存在至少一个合法无 bulge 匹配方案；`bulge_required` 表示只有带 bulge 才能匹配。计数单位为 guide ID + reference fragment + strand + PAM 坐标，即每条 guide 对应的 PAM 位点；即使同一位点存在多个 RNA/DNA bulge 比对方案，也只计数一次；任意符合共同规则的第三方 hit 均可找回该物理位点。两类位点的逐次计数直接保存在 `real.csv` 中。

一个案例只能证明本输入上的表现，不能代表所有物种或全基因组；测量重复不是独立的生物学数据重复。旧 7 配置的 84 次测量仍作为补充证据保存，其中当前主案例的 12 次记录被复用，而非新计时。

真实原始下载及 URL/SHA256 sidecar 在 `data/real/downloads/`；`selected_loci.json`、`download_manifest.json`、`species_tree.selected.nw` 保留来源、组装与坐标。`prepare --suite real` 从本地冻结下载重建输入，不重新联网获取可能已更新的数据。

### 测量口径与后续内存优化

- 精确 NGG；总 bulge ≤1 nt；总编辑默认 ≤3，编辑组除外。
- 当前穷举基线遍历全部已收录的 PAM 位点，并调用 `Project13_generating.refscan.exhaustive` 独立枚举 gap 放置。索引方法用短片段筛选和 DFS。两者共用 PAM 位点提取和结果格式，按完整 hit 集合的哈希核对命中及所有对齐。
- 仓库已公布的计时和图表使用旧的共享 DFS 基线。重新测量时使用新 label，避免混用两套计时。
- 计时包含必要的构建、整批搜索、外部进程启动、输出解析；不包含公共输入生成/转换和证据哈希。
- 内存为外部每 2 ms 采样的 worker + 子进程同时 RSS，包括 JVM；另存 OS 报告的 worker/child 峰值。它不是索引文件大小，也不是各数据结构的内存分解。
- 模拟数据先取每个 seed 内重复中位数，再跨 seed 取中位数及 min–max；真实数据取相同固定输入三次重复的中位数及 min–max。范围均不是置信区间。
- 第三方只统计其原生输出满足共同接受规则的位点，不执行补救比对。

同学合并内存优化模块时，保留 `CandidateSearcher.build()`、`.candidates`、`.search()` 及现有 hit 字段，即可直接重跑。若接口改变，只调整 `worker.py` 的本地方法适配。冻结输入和测量协议保持不变，每个新进程都会导入当时最新的生产代码。


### 物种树的文献依据

图中的树直接修剪自 [Ensembl Compara release 115 的物种树](https://raw.githubusercontent.com/Ensembl/ensembl-compara/release/115/conf/vertebrates/species_tree.branch_len.nw)，只保留六个研究物种并折叠单子节点，没有用三个选定基因重新推断物种树。来源文件及 SHA256 位于 `data/real/downloads/species_tree.release115.nw.source.json`。

亲缘关系的论文依据：Perelman P, Johnson WE, Roos C, et al. (2011). **A Molecular Phylogeny of Living Primates.** *PLoS Genetics*, 7(3): e1001342. [doi:10.1371/journal.pgen.1001342](https://doi.org/10.1371/journal.pgen.1001342)。参见 Figure 2 和 Results 的 Hominoidea 小节：人类与 Pan 为姐妹支，Gorilla 位于该支之外，Pongo 为 Homininae 的姐妹支；Pan 的两个研究物种组成一支。本文用于支持拓扑，图的直接数据源仍是 Ensembl，不能把数据库原树误称为该论文的原树。

图仅展示物种亲缘拓扑；绘制的水平线长度不表示遗传距离或分歧时间。物种树也不意味着 HBB/HBD/HPRT1 的各个基因树或每一个局部片段都具有完全相同的历史。

## 8. Scoring benchmark

本模块发布实验一的真实脱靶检测检验，以及[实验三的受控 CTSI/F 排名检验](Project13_benchmark_scoring/synthetic_control/README.md)。

**实验一：CFD 能否把检测到的脱靶排在前面？** 使用 CRISPOR 作者提供的 26,052 对 guide–target 记录，其中 154 条检测阳性，包含 27 个 assay 模板、26 条不同的 20 nt spacer。直接对已给定配对做无 gap 的逐位比较，调用当前 `Project13_scoring` 计算 CFD；不重新搜索基因组，不拟合新模型。

![CFD 与错配数基线在三种候选范围下的 ROC 和 precision–recall 曲线](benchmark_figures/scoring_benchmark1.png)

[SVG 矢量图](benchmark_figures/scoring_benchmark1.svg)。上排为 ROC，下排为 precision–recall；三列分别为全部作者候选、仅 NGG、NGG 且替换数 ≤3。灰色虚线分别表示随机排序的 ROC 和对应候选集的阳性比例。

| 候选范围 | 候选 / 检测阳性 | CFD AUROC | 错配数 AUROC | CFD AP | 错配数 AP |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 全部作者候选，NGG/NAG/NGA | 26,052 / 154 | 0.916 | 0.833 | 0.118 | 0.107 |
| 仅 NGG | 8,550 / 136 | 0.840 | 0.816 | 0.130 | 0.190 |
| NGG 且替换数 ≤3 | 886 / 96 | 0.776 | 0.653 | 0.317 | 0.263 |

AUROC 和 AP 越高，表示对这些检测标签的排序越好。AP 采用非插值定义，不等于某一个阈值的 precision 或百分比准确率。基线分数为**负错配数**，因此更少错配排在前面；相同分数作为并列处理。保存的指标同时包含两种方法及其配对差值的 95% 区间：按完整 20 nt spacer 组重采样 1,000 次，seed=13，不把同一 guide 的各个位点当成独立重复。

### 最小公开文件

下列 `data/`、`results/` 路径均相对于 `Project13_benchmark_scoring/`。只保存一份必要的序列和实验标签，避免再放一份重复的原始下载。重新运行所需的输入全部在公布的 CSV 中，运行时无需联网。

| 文件 | 用途 |
| :--- | :--- |
| `data/published/detection.csv` | 26,052 行，保留 `guide_id`、`target_seq`、`detected`、`published_cfd`、`cfd`、`mismatches`。`guide_id` 为原作者 20 nt spacer + 3 nt PAM；`target_seq` 同样为 20+3 nt。重新运行时根据序列重算 CFD 和错配数，不把已保存的分数当答案 |
| `data/published/metrics.csv` | 三种范围 × 两种指标 × 两种方法及其差值，共 18 行；保留区间、样本数、阳性数和 spacer 组数 |
| `data/sources.json` | 原始下载链接、固定作者仓库版本、原始文件及公开 CSV 的 SHA256、字段映射、既有计算版本与设置 |
| `benchmark.py`、`metrics.py`、`plot.py`、`__main__.py` | 重新评分、计算统计量和重绘结果的必要代码 |
| `../benchmark_figures/scoring_benchmark1.png`、`.svg` | 可直接查看的结果图 |

`published_cfd` 只用于与作者数值对照，不参与预测或排序。当前实现与作者公布数值的最大绝对差约为 **5×10⁻¹³**，这是计算一致性检查；AUROC/AP 则评价与实验检测标签的关系。

### 安装、复算与重绘

实验一使用 NumPy 计算，使用 Matplotlib 绘图。已安装统一 benchmark 依赖的环境可直接运行以下命令。所有命令从项目根目录执行。

```bash
python -m pip install -r requirements-benchmark.txt

# 用已公布的位点 CSV 重绘，不重新评分或进行 bootstrap
python -m Project13_benchmark_scoring plot

# 用当前生产 CFD 重新评分并计算置信区间，输出到本地 results/rerun/
python -m Project13_benchmark_scoring run --label rerun

# 根据新运行的位点表绘图，不覆盖公布图
python -m Project13_benchmark_scoring plot --results Project13_benchmark_scoring/results/rerun/detection.csv --image Project13_benchmark_scoring/results/rerun/detection.png

# 如需 SVG，使用同样的命令并把 --image 后缀改为 .svg
python -m unittest discover -s tests -p test_scoring_benchmark.py -v
```

`run` 默认 `--bootstrap 1000 --seed 13`，保存 `detection.csv`、`metrics.csv` 和记录输入/生产源码哈希的 `audit.json`。`--data` 可指定相同格式的其他输入表。再次使用同一个 `--label` 会覆盖该本地结果目录中的同名文件；新实验应使用新 label。生成的 `results/` 与缓存不提交 Git。

### 结论边界与来源

CFD 在全部候选和 NGG 且替换数 ≤3 的子集中提供一定的检测排序证据，效果随候选范围变化。仅 NGG 时 CFD 的 AP **低于**错配数基线，因此不能声称所有指标都优于简单基线。全部候选阳性率仅 0.59%，高 AUROC 与低 AP 可以同时出现；跨候选范围比较 AP 时还受到阳性比例变化影响。

这是既有实验数据的回顾性检验，不是新的湿实验，也不声称与 CFD 建模数据完全独立或严格复现原论文全部筛选条件。未检测到不等于任何条件下都不会切割。它不验证 bulge 扩展、切割强弱、完整 CTSI/F 排名或 `s0/i0` 的生物学最优值。代码和说明有 AI 协助，公布数字来自实际计算。

- Haeussler et al. (2016), *Evaluation of off-target and on-target scoring algorithms and integration into the guide RNA selection tool CRISPOR*. [doi:10.1186/s13059-016-1012-2](https://doi.org/10.1186/s13059-016-1012-2)。原始候选表来自固定版本的 [Microsoft/Elevation 作者仓库](https://github.com/microsoft/Elevation/blob/88b45e2e2cdbf9970684a290f5bf3edb1b29a53e/CRISPR/data/offtarget/Haeussler/fig2-crisporData_withReadFraction.tab)。
- Doench et al. (2016), *Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9*. [doi:10.1038/nbt.3437](https://doi.org/10.1038/nbt.3437)。项目使用的 CFD 错配/PAM 系数及其来源已在 `Project13_scoring/data/cfd/manifest.json` 中保存，此处不重复复制系数表。

### 实验三：CTSI / F 十二级顺序与参数敏感性

使用12个wanted、4个unwanted物种，构造八类情境，每类12个不同条件等级，共96条guide。预期顺序在评分前按覆盖数、位点数和同位置/类型的嵌套错配变化确定，不读取CFD或F，也不构造另一套综合参考分数。不同情境之间没有预设标准总排名。

实际调用当前搜索和评分模块，4,044个位点与独立双链NGG枚举一致。默认`s0=i0=1`时，528/528对组内严格关系符合，八条十二级比较链全部符合，无并列或反向；分别扫描`s0`或`i0`为0.1、0.2、0.5、1、2、5、10时，组内顺序均保留，全列表排名则随风险惩罚变化。

![八类情境的十二级预期顺序与F](Project13_benchmark_scoring/synthetic_control/figures/02_expected_order_results.png)

[设计与复现](Project13_benchmark_scoring/synthetic_control/README.md) · [完整结果、参数变化与limitation](Project13_benchmark_scoring/synthetic_control/RESULTS.md) · [SVG矢量图](Project13_benchmark_scoring/synthetic_control/figures/02_expected_order_results.svg)

```bash
python -m pip install -r requirements-benchmark.txt

# 从固定seed重建数据，真实搜索和评分，分析、绘图并运行12项测试
python -B -X utf8 -m Project13_benchmark_scoring run-synthetic

# 直接用公布的小表重绘六张图
python -B -X utf8 -m Project13_benchmark_scoring plot-synthetic
```

实验三代码、必要条件/结果小表及PNG/SVG位于`Project13_benchmark_scoring/synthetic_control/`。完整参考序列、搜索bundle等大中间文件按固定seed生成并忽略，不上传历史备份或压缩包。默认使用当前仓库的生产模块，不需要另外下载原独立benchmark包。

这是人工受控条件下的方向一致性和实现检查，528对关系并不独立，不能解释为湿实验准确率或最优惩罚参数的验证。相似度情境固定嵌套错配位置/类型，不能推广为任意位点仅凭错配数量就有确定切割顺序。收益与风险同时增加的补偿例子单独作为limitation，不计入528对关系。实验一的原有数据与结果保持独立。
