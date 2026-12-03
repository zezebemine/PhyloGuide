# Project13_generating

来自提供的 `BMI_ica_Project13_code.zip`。原 `sim/` 改名为 `Project13_generating/`，原 `refscan/` 放入本模块的 `refscan/` 子包。演化、相似拷贝、预设和数据格式沿用原包，未改变生成算法。

## 独立生成

```powershell
python -m Project13_generating.cli generate --preset v0 --seed 13 --out generated_data/v0
```

```python
from Project13_generating import DatasetGenerator

info = DatasetGenerator("v0", seed=13).run("generated_data/v0")
```

`v0/v1/v2/v3` 是原包的四套预设。v0 包含 8 个物种、3 个基因、72 条外显子记录。`DatasetGenerator.config` 可以直接查看本次使用的原始配置。

输出文件：

| 文件 | 内容 |
|---|---|
| `sequences.fasta` | 每个物种、基因、外显子的独立序列 |
| `refs.tsv` | reference ID、物种、基因、外显子序号、CDS 起点和序列长度 |
| `tree.nwk` | 物种树 |
| `groups.tsv` | wanted / near / far 原始分组 |
| `config.json` | 预设、seed、参数、目标基因和各 scope |
| `rules.json` | 供参考扫描使用的明确规则 |
| `scenarios.json` | 植入的相似拷贝情形 |
| `meta.json` | 生成后的实测统计 |

仅执行 `generate` 不会产生 hits、truth 或 CFD。

## 接到搜索和评分

```powershell
python -m project13_ui run --dataset generated_data/v0 --scope wanted --out output
```

也可以一次完成三部分：

```powershell
python -m project13_ui generate --preset v0 --seed 13 --out generated_data/v0
python -m project13_ui run --dataset generated_data/v0 --scope wanted --out output
```

转换只发生在 `project13_ui.pipeline.load_generated_inputs()`：

1. FASTA 外显子记录转换为搜索需要的 `genes` 字典列表，各片段不拼接。
2. 参考片段本身是编码外显子，因此 `[0, sequence_length)` 作为 exon/CDS。
3. 从 `config.scopes` 选择 wanted 物种，其余物种组成 unwanted。
4. 为所有物种指定 `config.target_gene`，其他基因保留以计算 I。

搜索坐标是**每条参考片段内的 0-based half-open 坐标**。生成器 `refs.tsv` 的 `cds_start` 是另一层累计 CDS 偏移，不直接当作搜索的局部坐标。原始外显子序号/偏移保留在数据集文件中。

三个模块互不导入，生成端也不预先计算 CFD 或最终排名。

## 可选的参考扫描、truth 和自检

原包的功能保留为独立子包，只有主动调用才运行：

```powershell
python -m Project13_generating.refscan.cli scan --data generated_data/v0
python -m Project13_generating.refscan.cli label --data generated_data/v0
python -m Project13_generating.refscan.cli check --data generated_data/v0
```

这些命令写出参考 `sites.tsv`、`candidates.tsv`、`hits.tsv`，并为各 scope 写出规则推导的 `truth.tsv`。参考扫描的 hits 格式和搜索模块的输出不同，不能直接交给 `GuideScorer`。参考规则也不含 bulge：近 PAM 的 12 nt 要完全一致，远端 8 nt 最多 2 个错配。

truth 由参考命中和明文规则推出；真实数据的这类标签仅是参考标签，不是实验测得的真值。未来 benchmark 应按 spacer 序列关联候选，并明确候选集和搜索规则差异。

原包其他入口：

```powershell
python -m Project13_generating.cli sweep --preset v0 --seed 13 --factors 0.5,1,2 --out out/sweep
python -m Project13_generating.cli import-real --source real_input --target GENE --out generated_data/real
python -m Project13_generating.golden --check tests/golden.json
```

`sweep` 包含参考扫描、标签和自检；常规三模块运行不执行 sweep。

## 完整测试

先准备原包中依赖数据文件的测试，再执行统一测试：

```powershell
python -m Project13_generating.cli generate --preset v0 --seed 13 --out out/v0
python -m Project13_generating.refscan.cli scan --data out/v0
python -m Project13_generating.refscan.cli label --data out/v0
python -m Project13_generating.cli generate --preset v3 --seed 13 --out out/v3
python -m Project13_generating.refscan.cli scan --data out/v3
python -m Project13_generating.refscan.cli label --data out/v3
python -B -m unittest discover -s tests -v
```

本版已验证 67 项全部通过，没有跳过。四套生成预设的文件指纹与原包 `tests/golden.json` 一致。`out/` 等生成目录被 Git 忽略，不随源码上传。
