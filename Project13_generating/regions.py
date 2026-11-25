"""Per-position rate multipliers: exon/intron plus the three block classes.

Block semantics (brief: conserved within the clade / shared with taxa outside /
taxon-specific):

  clade_conserved : slow inside the chosen clade, normal outside
  shared_outside  : slow everywhere      -> guides also match outside the scope
  taxon_specific  : fast on terminal branches only -> one taxon at a time
  neutral         : normal

A branch is "inside" a clade when every taxon below it belongs to that clade;
`evolve.genome_weights` passes the per-clade membership down.

中文说明：
按位置给出突变速率倍数（外显子/内含子 + 三类区块）。

  clade_conserved ：在指定 clade 内部的枝上变慢，clade 外部枝正常
                    → 结果是"scope 内高度一致"的 guide 更容易出现
  shared_outside  ：所有枝都变慢
                    → scope 内外都一致，因此这类 guide 会被"scope 外也有"否掉
  taxon_specific  ：只在末端枝上加速
                    → 每个物种各自变化，覆盖度上不去
  neutral         ：正常速率，作为对照基线

判定一条枝是否"在 clade 内"：这条枝下面所有物种都属于该 clade 才算；
这个布尔值由 evolve.genome_weights 沿树传下来。
"""

from __future__ import annotations


def rate_for(kind: str, inside: bool, terminal: bool) -> float:
    """给定区域类型、是否在 clade 内、是否末端枝，返回突变速率倍数。

    参数
    ----
    kind     : "clade_conserved" / "shared_outside" / "taxon_specific" / "neutral"
    inside   : 这条枝是否整个落在该区块指定的 clade 内部
    terminal : 这条枝是否连接到末端物种（叶节点）

    返回
    ----
    倍数：0.1 表示"比中性慢十倍"，3.0 表示"快三倍"。这个倍数会乘到枝长上，
    决定该位置在这条枝上的期望突变数。
    """
    if kind == "clade_conserved":
        # clade 内慢、clade 外正常：让"scope 内一致、scope 外不同"
        return 0.10 if inside else 1.00
    if kind == "shared_outside":
        # 全域都慢：scope 内外都一致，故意做成"覆盖满但会被脱靶否决"
        return 0.10
    if kind == "taxon_specific":
        # 只有末端枝加速：每个物种各自漂变，任何 20-mer 都难以跨物种保持
        return 3.00 if terminal else 1.00
    # 未标注区域：基线
    return 1.00
