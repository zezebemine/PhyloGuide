# 实验三：十二级明确优劣关系下的 CTSI/F 检验

当前版本：2026-12-04，seed=20261204。使用12个wanted物种W1–W12、4个unwanted物种U1–U4。八类情境各12个不同条件等级，每级一条guide，共96条；每类形成一条十二候选比较链，共8条链。

每条链产生12×11÷2=66对预期关系，八类合计528对。答案只有组内先后顺序，不计算另一个综合参考分数；不同情境之间没有预设标准总排名。结果见[实验三报告](../../benchmark_figures/scoring_results/experiment3/RESULTS.md)，指定的三类结果合并为[一张总图](../../benchmark_figures/scoring_benchmark3.png)。

## 1. 八类情境如何形成十二级

下表的L为0–11，对应显示等级1–12；等级1更理想。除列出的变化以外，其余角色、PAM和受控错配类型保持固定。

| 情境 | 固定条件 | 从等级1到等级12的变化 |
|---|---|---|
| target_precision：目标匹配精确度 | 每个wanted物种一个目标，无风险 | 有一个固定错配的wanted物种数从0增加到11，剩余目标精确匹配 |
| target_supplement：额外目标匹配 | 每个wanted物种保留一个精确主目标，再有一个额外目标；无风险 | 额外目标出现一个固定错配的物种数从0增加到11；C始终为1 |
| wanted_coverage：目标覆盖 | 无风险，被覆盖物种只有一个精确目标 | 覆盖wanted物种数从12减少到1，不增加其他位点来补偿 |
| S_count：跨物种风险数量 | 满wanted覆盖、每物种一个精确目标，I=0 | 每个unwanted物种中的一错配TARGET风险位点数从0增加到11 |
| I_count：其他基因风险数量 | 满wanted覆盖、每物种一个精确目标，S=0 | 全部16个物种中，每物种的一错配OTHER位点数从0增加到11 |
| S_similarity：跨物种风险相似度 | 满wanted覆盖；每个unwanted物种一个TARGET风险位点，I=0 | 逐个物种移除嵌套错配，使四个风险位点从各3错配走到全部精确匹配 |
| I_similarity：其他基因风险相似度 | 满wanted覆盖；全部16物种各一个OTHER风险位点，S=0 | 按同一预定进度逐步移除OTHER位点错配，从各3错配走到全部精确匹配 |
| joint_dominance：覆盖下降、风险增加 | 目标位点精确，风险位点均为相同一错配 | wanted覆盖数为12−L；每个unwanted的S风险位点数和每个物种的I风险位点数均为L |

这次不是原来“四个等级×三个背景”的重画。每类12条guide有12种不同的条件，在当前生产模型中得到12个不同的组内F。每类guide编号按等级递增：g001–g012、g013–g024，依次到g085–g096。

12个wanted是为了使单纯的覆盖情境也能形成12个非零覆盖等级。4×4的物种配对数不能替代覆盖等级数；本模型对物种等权，同样覆盖数量的不同物种组合不能自动指定优劣。

## 2. 相似度情境的十二步

guide末尾固定AAA，替换仅在第18、19、20位，都是PAM方向DNA的A→T。0、1、2、3错配分别对应AAA、TAA、TTA、TTT，因此错配位置和类型嵌套。比较风险时，移除这些错配使位点更像guide，预期更不理想。

S_similarity中，四个unwanted物种的错配数依次为：

| 等级 | U1、U2、U3、U4的错配数 |
|---:|---|
| 1 | 3、3、3、3 |
| 2 | 2、3、3、3 |
| 3 | 2、2、3、3 |
| 4 | 2、2、2、3 |
| 5 | 2、2、2、2 |
| 6 | 1、2、2、2 |
| 7 | 1、1、2、2 |
| 8 | 1、1、1、2 |
| 9 | 1、1、1、1 |
| 10 | 0、1、1、1 |
| 11 | 0、0、1、1 |
| 12 | 0、0、0、0 |

预定的移除进度为0、1、2、3、4、5、6、7、8、9、10、12个错配；最后一步移除余下两个错配，不假设相邻等级间距相等。I_similarity将同一进度放大四倍，作用于16个物种的OTHER位点：例如第一步为16个3错配位点，第二步为4个2错配、12个3错配位点，最后全部精确匹配。每一步只沿风险增强的方向变化，位点数量不变。

S_similarity末级还使所有unwanted都有精确目标，C归零；I_similarity改变的是OTHER，不改变C。

## 3. 序列与实际搜索

共有4,044个参考片段，每个片段植入一个20 nt位点和AGG PAM，两个短侧翼各6 nt。不同reference_id代表不同物理位点。候选前17 nt按固定seed生成，任意两条guide的Hamming距离至少9，避免不同候选之间近似命中。生成器不读取CFD系数，也不根据结果挑seed。

`enumerate_sites()`独立穷举正反链上的NGG，接受无gap且Hamming≤3的配对。`benchmark.py`实际调用生产CandidateSearcher，冻结96条候选，再逐物理位点与枚举结果核对。实际找回4,044个位点，交给生产GuideScorer评分。没有用手填分数替代搜索或评分。

## 4. CTSI/F 与检验口径

生产公式保持不变：

\[
C=C_W(1-C_U),\quad
T=\frac{\sum_{s\in W}\sum_{h\in TARGET_s}CFD_h}{12},\quad
S=\frac{\sum_{s\in U}\sum_{h\in TARGET_s}CFD_h}{4},\quad
I=\frac{\sum_{s\in W\cup U}\sum_{h\in OTHER_s}CFD_h}{16}.
\]

\[
F=\frac{CT}{(1+S/s_0)(1+I/i_0)},\qquad s_0=i_0=1.
\]

C要求合法PAM、零错配、零bulge的目标覆盖。T/S/I物种内先对不同物理位点的原始CFD求和，再对全部对应物种取平均，零命中物种留在分母。按同PAM选最高已知CFD的逻辑照常使用；本面板全部无gap。

主要指标是预先声明的严格成对顺序符合率：预期A优于B时，只有F_A>F_B才算正确。F相等单独记为tie，反向记为reversed。辅助报告每条十二候选链的Kendall tau-b和整链是否完全一致。F用生产有理数保留精确并列，不用guide编号打破生物学分数并列。

同一条链的66对比较并不独立，八条链也不是湿实验重复。不为未规定顺序的跨情境候选对判对错，不为人工顺序构造ROC/AUC；外部实验一的真实检测标签ROC/AUC保持原样。

## 5. 全列表参数扫描与位点解释

全体96条guide统一使用同一组参数。分别扫描s0或i0取0.1、0.2、0.5、1、2、5、10，另一参数固定1；不进行单条guide独立调参。

除检查528对关系是否保持外，还记录每条guide相对默认设置的F、倍数和竞争名次变化。以端点0.1、10下绝对变化≥10名作为展示阈值，完整保留达到阈值的全部候选，并区分自身F改变和自身F不变、仅竞争引起的变化。阈值不表示统计显著性。

代表案例和具体竞争者按新数据重新计算，见实验三报告第4节及rank_change相关表。它们反映模型的风险偏好，不能解释为真实切割或安全性改变，也不能据此挑选湿实验最优参数。

## 6. 独立 limitation 与证据边界

`data/limitation_input.json`保留原截图例子的4 wanted、4 unwanted任务，不扩成主面板的16物种。每次仍真实搜索并重新评分：g01只有一个精确目标/物种且无风险，F=1；g44有三个精确目标/物种并有S风险，F≈2.171866。它展示目标位点数可能补偿风险，不分配明确优劣，不进入528对或参数扫描分母。

十二级面板增加了条件数量，不代表独立生物学样本增加。固定嵌套错配和同方向数量变化在当前模型下天然具有单调倾向，因此通过检验主要支持基本方向与代码实现一致。它不能证明完整CTSI/F的湿实验准确性，也不能推广为任意两错配位点都比任意一错配位点更难切割。

## 7. 复现与文件

从项目仓库根目录一键运行实际搜索、评分、顺序检验、参数分析、绘图、报告更新及12项测试：

```powershell
python -m pip install -r requirements-benchmark.txt
python -B -X utf8 -m Project13_benchmark_scoring run-synthetic

# 只用已公布的小表重绘合成总图，不运行搜索或评分
python -B -X utf8 -m Project13_benchmark_scoring plot-synthetic
```

默认使用当前仓库的`Project13_searching`和`Project13_scoring`；可用`PROJECT13_ROOT`指定另一生产代码目录。生产算法、参数和比较规则不变；输出目录及合成绘图布局已统一。运行记录中的`production_commit`和源码哈希对应实际运行时的检出版本。

也可以逐步执行，例如`python Project13_benchmark_scoring/synthetic_control/benchmark.py`；首次运行须先执行`generate_data.py`。代码和输入路径相对于本目录；所有结果均写到仓库根目录的 `benchmark_figures/scoring_results/experiment3/`。

| 文件 | 用途 |
|---|---|
| generate_data.py | 固定条件、序列、独立枚举以及评分前的答案 |
| benchmark.py | 实际搜索、生产CFD/CTSI/F与全列表参数扫描 |
| evaluate_order.py | 严格关系、并列/反向、整链与独立limitation |
| analyze_rank_changes.py | 全部大幅变化、位点清单、逐对竞争关系 |
| plot_results.py / write_report.py | 从当前结果绘制合成总图并更新外部结果报告 |
| test_benchmark.py | 12项科学一致性与归一化检查 |
| data/protocol.json / candidates.tsv | 新设计、seed、96条候选及逐级条件 |
| data/expected_order.tsv / expected_pairs.tsv | 八条十二级答案与528对关系 |
| data/references.fasta / oracle_sites.tsv | 4,044个参考片段和独立枚举命中 |
| benchmark_figures/scoring_results/experiment3/baseline.tsv / within_group_ranks.tsv | 全列表CTSI/F、名次与组内比较 |
| benchmark_figures/scoring_results/experiment3/global_scores.tsv / order_metrics.tsv | 参数扫描分数与各设置符合情况 |
| benchmark_figures/scoring_results/experiment3/rank_change*.tsv / large_rank_changes.tsv | 名次变化的位点与竞争者解释 |
| benchmark_figures/scoring_results/experiment3/audit.json / order_audit.json | 输入、生产源码和答案哈希 |
| benchmark_figures/scoring_benchmark3.png/.svg | 一张合成总图：A 预期顺序与F，B 参数敏感性，C 排名变化原因 |

本目录只保留代码、固定seed和条件、limitation输入；分析结果小表、报告和PNG/SVG统一放到 `benchmark_figures/`。完整搜索输入、FASTA、独立枚举、搜索bundle和逐对比较明细由`run-synthetic`重建，按输入目录及 `benchmark_figures/scoring_results/.gitignore` 排除；不上传历史备份、压缩包或旧四级结果。`plot-synthetic`可直接使用公布的小表，不依赖这些大文件。
