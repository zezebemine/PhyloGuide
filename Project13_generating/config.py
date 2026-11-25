"""Parameters, gene models and the v0 default configuration.

中文说明：参数、基因模型、区块布局与四套预设（含平衡树构造）。

本文件是"要造什么样的数据"的唯一出处：物种与分组、树、基因与外显子、区块比例、
突变与插入删除的速率、随机种子。它本身不做任何演化，只负责把设定描述清楚。
"""

from __future__ import annotations

import json
import random
from dataclasses import dataclass, replace
from pathlib import Path

# 允许的区块类型（对应题面的三类区域 + 中性对照）
BLOCK_KINDS = ("clade_conserved", "shared_outside", "taxon_specific", "neutral")


@dataclass(frozen=True)
class Block:
    """基因上的一段特殊区域：类型、所属 clade、起止坐标（基因坐标，左闭右开）。"""

    start: int
    end: int
    kind: str
    clade: str = "wanted"

    def __post_init__(self) -> None:
        # 类型与区间在构造时就校验，避免后面出现"未知区块类型"
        if self.kind not in BLOCK_KINDS:
            raise ValueError(f"unknown block kind: {self.kind}")
        if not (0 <= self.start < self.end):
            raise ValueError(f"bad block interval: {self.start}-{self.end}")


@dataclass(frozen=True)
class GeneSpec:
    """一个基因的结构：外显子/内含子的区间（基因坐标）、总长、区块。"""

    name: str
    length: int                                    # 基因总长（外显子 + 内含子）
    exons: tuple[tuple[int, int], ...]             # 每个外显子的 [起, 止)
    introns: tuple[tuple[int, int], ...]           # 每个内含子的 [起, 止)
    blocks: tuple[Block, ...] = ()                 # 区块（必须整段落在某个外显子内）


def clade_taxa(cfg: "Config", name: str) -> tuple[str, ...]:
    """把 clade 名字翻译成物种列表：wanted / near / far / wanted_near / all。"""
    wanted, near, far = cfg.groups["wanted"], cfg.groups["near"], cfg.groups["far"]
    table = {
        "wanted": wanted,
        "near": near,
        "far": far,
        "wanted_near": wanted + near,
        "all": wanted + near + far,
    }
    if name not in table:
        raise KeyError(f"unknown clade {name!r}; expected one of {sorted(table)}")
    return table[name]


def make_gene(name: str, exon_lengths: list[int], intron_lengths: list[int],
              blocks: tuple[Block, ...] = ()) -> GeneSpec:
    """按"外显子长度 / 内含子长度"造一个基因结构，并做三项校验。

    校验：内含子数量 = 外显子数量 - 1；编码区总长必须是 3 的倍数（否则读框错）；
    每个区块必须整段落在某一个外显子内部，且区块之间不能重叠。
    """
    if len(intron_lengths) != len(exon_lengths) - 1:
        raise ValueError("need exactly len(exons)-1 introns")
    if sum(exon_lengths) % 3:
        raise ValueError("coding length must be a multiple of 3")
    exons, introns = [], []
    pos = 0
    for index, length in enumerate(exon_lengths):
        if length <= 0:
            raise ValueError("exon lengths must be positive")
        exons.append((pos, pos + length))
        pos += length
        if index < len(intron_lengths):
            introns.append((pos, pos + intron_lengths[index]))
            pos += intron_lengths[index]
    # 区块必须完整落在某个外显子里（不能跨外显子接头，也不能落进内含子）
    for block in blocks:
        if not any(start <= block.start and block.end <= end for start, end in exons):
            raise ValueError(f"block {block.start}-{block.end} is not inside one exon")
    # 区块之间禁止重叠
    ordered = sorted(blocks, key=lambda b: b.start)
    for left, right in zip(ordered, ordered[1:]):
        if left.end > right.start:
            raise ValueError(f"blocks overlap: {left.start}-{left.end} and {right.start}-{right.end}")
    return GeneSpec(name=name, length=pos, exons=tuple(exons), introns=tuple(introns), blocks=blocks)


# 区块布局方案：只给"每类区块占编码序列的比例"，具体坐标由 place_blocks 随机落。
# 这些是**设计参数**，不是测出来的量：生物学只规定"有多少受约束的序列"，
# 不规定"其中多少只在某个 clade 内保守、多少全域保守"。给两套方案便于扫描比较。
BLOCK_PLANS = {
    # 调好的方案：让每个 scope 都能拿到足够多的正样本
    "design": (
        ("clade_conserved", "wanted", 0.20),       # scope 内保守：正样本的主要来源
        ("shared_outside", "wanted", 0.15),        # 全域保守：覆盖满但会被脱靶否决
        ("clade_conserved", "wanted_near", 0.12),  # 更宽 clade 的保守区
        ("taxon_specific", "wanted", 0.08),        # 物种特异：覆盖度上不去
    ),
    # 更接近真实编码基因：大部分约束是全域共享的，clade 专属/谱系特异的部分很小
    "biological": (
        ("shared_outside", "wanted", 0.35),
        ("clade_conserved", "wanted_near", 0.08),
        ("clade_conserved", "wanted", 0.04),
        ("taxon_specific", "wanted", 0.03),
    ),
}
BLOCK_PLAN = BLOCK_PLANS["design"]


def place_blocks(gene: GeneSpec, plan, rng, min_len: int = 100,
                 max_share: float = 0.6, attempts: int = 500) -> GeneSpec:
    """Lay out blocks by *fraction of coding length*, inside exons, non-overlapping.

    Placement is random (given the rng) but reproducible; nothing is hard-coded
    to a hand-picked coordinate any more.

    中文说明：按"占编码长度的比例"把区块随机放进外显子内部（不重叠、可复现）。

    参数
    ----
    plan      : (类型, clade, 占比) 的列表
    rng       : 随机数发生器（同一 seed 得到同一布局）
    min_len   : 区块长度下限（太短的区块放不下几个 20-mer 窗口）
    max_share : 单个区块最多占"最大外显子"的比例，避免一个区块塞满外显子
    attempts  : 每个区块最多尝试几次，失败则给出可读报错（而不是静默少一块）
    """
    coding = sum(end - start for start, end in gene.exons)   # 编码区总长
    largest = max(end - start for start, end in gene.exons)  # 最大外显子长度
    # 预先算"计划要放多少 bp"，失败报错时可以告诉使用者到底要了多少
    planned = sum(min(max(min_len, int(round(fraction * coding))), int(max_share * largest))
                  for _, _, fraction in plan)
    occupied: list[tuple[int, int]] = []
    blocks: list[Block] = []
    for kind, clade, fraction in plan:
        length = max(min_len, int(round(fraction * coding)))
        length = min(length, int(max_share * largest))
        if length < min_len:
            raise ValueError(f"{kind}: requested block of {length} bp is below min_len")
        for _ in range(attempts):
            start, end = rng.choice(gene.exons)
            room = end - start - length
            if room < 1:
                continue
            block_start = start + rng.randrange(1, room + 1)
            block_end = block_start + length
            # 与已放置区块重叠就重试
            if any(block_start < stop and block_end > begin for begin, stop in occupied):
                continue
            blocks.append(Block(block_start, block_end, kind, clade))
            occupied.append((block_start, block_end))
            break
        else:
            raise ValueError(
                f"could not place a {kind} block of {length} bp in {gene.name}: the plan asks for "
                f"{planned} block bp in {coding} bp of coding sequence spread over "
                f"{len(gene.exons)} exons (min_len={min_len}, max_share={max_share:.0%}). "
                "Reduce the block plan, the conservation factor, or min_len"
            )
    return replace(gene, blocks=tuple(sorted(blocks, key=lambda b: b.start)))


def with_block_plan(cfg: "Config", plan_name: str) -> "Config":
    """Re-place the blocks of every gene using another plan from BLOCK_PLANS.

    中文说明：换用另一套区块方案重新落点（扫描"布局方案"这个因子时用）。"""
    plan = BLOCK_PLANS[plan_name]
    rng = random.Random(f"{cfg.seed}|blocks|{plan_name}")
    genes = []
    for gene in cfg.genes:
        if not gene.blocks:
            genes.append(gene)
            continue
        genes.append(place_blocks(replace(gene, blocks=()), plan, rng))
    return replace(cfg, genes=tuple(genes))


def with_conservation(cfg: "Config", factor: float) -> "Config":
    """Scale every block by *factor* (the 'sequence conservation' sweep knob).

    中文说明：把所有区块的长度乘上 factor 并重新落点（扫描"保守程度"这个因子）。

    注意 factor 是**改比例**（区块更长/更短），不是改保守区的速率倍数。
    若总比例超过 100% 就放不下，这里提前给出可读报错与"最多能放大多少倍"。
    """
    if factor == 1.0:
        return cfg
    rng = random.Random(f"{cfg.seed}|blocks|{factor}")
    genes = []
    for gene in cfg.genes:
        if not gene.blocks:
            genes.append(gene)
            continue
        coding = sum(end - start for start, end in gene.exons)
        plan = [(block.kind, block.clade, (block.end - block.start) / coding * factor)
                for block in gene.blocks]
        planned = sum(share for _, _, share in plan)
        if planned > 1.0:
            raise ValueError(
                f"{gene.name}: conservation factor {factor:g} asks for {planned:.0%} of the "
                f"{coding} bp coding sequence to be under a block; the blocks cannot fit. "
                f"Use a factor below {1.0 / (planned / factor):.2f} or start from a smaller plan"
            )
        genes.append(place_blocks(replace(gene, blocks=()), plan, rng))
    return replace(cfg, genes=tuple(genes))


@dataclass(frozen=True)
class Config:
    """一整套生成参数。"""

    seed: int
    groups: dict[str, tuple[str, ...]]          # wanted / near / far 三组物种
    newick: str                                 # 物种树（Newick 文本）
    genes: tuple[GeneSpec, ...]                 # 基因列表（第一个是目标基因）
    target_gene: str
    scopes: dict[str, tuple[str, ...]]          # 三份 scope（必须都是树上的 clade）
    gc: float = 0.50                            # 祖先序列的 GC 含量
    intron_rate: float = 4.0                    # 内含子相对外显子的突变速率倍数
    rho_indel: float = 0.02                     # 插入删除相对替换的速率
    min_exon_len: int = 100                     # 外显子最短长度（删除不得再短）
    generations: int = 0                        # 代数（每个末端到根的分叉层数）
    per_generation: float = 0.0                 # 每一代的突变预算
    stop_guard: bool = True                     # 是否拒绝会产生终止密码子的替换（实验开关）
    indel_exons: bool = True                    # 是否允许外显子内的帧内 indel
    n_similar_copies: int = 3                   # 植入的"相似序列"份数
    similar_copy_mismatches: tuple[int, ...] = (0, 1, 2)   # 每份拷贝的远端错配数（循环使用）

    @property
    def depth(self) -> float:
        """树深 = 代数 × 每代预算（派生量，不单独存字段，避免两处不一致）。

        Tree depth = generations × per-generation budget.  It is derived, not
        stored: keeping it as an independent attribute invites the two to drift
        apart whenever one of them is scaled (which is exactly what happened in
        the sweep before per_generation was scaled too).
        """
        return self.generations * self.per_generation

    def to_json(self) -> dict:
        """Export config.json: the full parameter snapshot, easy to reproduce from.

        `depth` is the one derived value in the snapshot.  It is written for
        readability (a reader should not have to multiply), and `check`
        asserts that it equals `generations * per_generation` *and* the depth
        measured from the tree, so it cannot drift unnoticed.  Everything else
        here is a real input parameter.

        中文说明：导出 config.json 的内容（完整参数快照，便于复现）。
        快照里唯一一个派生量是 `depth`：写出来是为了方便阅读（读者不必自己乘），
        而 `check` 会断言它 = `generations × per_generation`、并且与从树实测的深度一致，
        所以它不会悄悄漂移；其余字段都是真正的输入参数。
        """
        return {
            "seed": self.seed,
            "groups": {k: list(v) for k, v in self.groups.items()},
            "newick": self.newick,
            "target_gene": self.target_gene,
            "scopes": {k: list(v) for k, v in self.scopes.items()},
            "gc": self.gc,
            "intron_rate": self.intron_rate,
            "rho_indel": self.rho_indel,
            "min_exon_len": self.min_exon_len,
            "depth": self.depth,
            "generations": self.generations,
            "per_generation": self.per_generation,
            "stop_guard": self.stop_guard,
            "indel_exons": self.indel_exons,
            "n_similar_copies": self.n_similar_copies,
            "similar_copy_mismatches": list(self.similar_copy_mismatches),
            "genes": [
                {
                    "name": g.name,
                    "length": g.length,
                    "exons": [list(e) for e in g.exons],
                    "introns": [list(i) for i in g.introns],
                    "blocks": [{"start": b.start, "end": b.end, "kind": b.kind, "clade": b.clade}
                               for b in g.blocks],
                }
                for g in self.genes
            ],
        }


def _uniform_tree(levels: int, per_generation: float, wanted: list[str], near: list[str],
                  far_groups: list[tuple[str, list[str]]]) -> str:
    """Balanced tree in which every edge is exactly one generation.

    The model's definition of "same generation" is *structural*: every extant
    species sits `levels` branching steps below the root, and every step carries
    the same mutation budget `per_generation`.  A tip's total path is therefore
    `levels * per_generation`, and **every tip has the same number of
    generations** - not merely the same total branch length.

    Layout: root -> {wanted_near, far_1 ... far_k}; wanted_near -> {wanted, near}.
    Each root child therefore hangs `levels-1` edges above its leaves, and
    wanted/near hang `levels-2`.  A balanced binary subtree with k generations
    holds exactly 2**k leaves, so every clade size must be a power of two; the
    builder refuses anything else rather than quietly producing a tree in which
    some lineages take fewer generations.

    中文说明：生成"每一代预算相同"的平衡树（Newick 文本）。

    "同代"的定义是结构性的：每个现存物种都位于根下方 `levels` 条边处，
    每条边就是一"代"、携带同样的突变预算 `per_generation`。于是每个末端的
    总枝长都是 `levels × per_generation`，**代数也完全相同**——注意这不是
    "枝长和相等"这一个条件能保证的。

    形状：根 → {wanted_near, far_1 … far_k}；wanted_near → {wanted, near}。
    因此每个根子节点到叶子是 `levels-1` 条边，wanted/near 到叶子是 `levels-2` 条边。
    平衡二叉树每层二等分，所以每个 clade 的物种数必须是 2 的幂；
    不满足就直接报错，绝不悄悄生成一棵"有些谱系少分叉几次"的树。
    """
    budget = per_generation

    def children(names: list[str], height: int) -> str:
        """返回某个节点的"孩子串"（每个孩子带枝长），节点到叶子共 height 条边。"""
        if height < 1:
            raise ValueError(f"cannot place {len(names)} leaves in {height} generation(s)")
        if len(names) != 2 ** height:
            raise ValueError(
                f"clade of {len(names)} species cannot fill {height} generations "
                f"(a balanced subtree needs {2 ** height} leaves)")
        if height == 1:
            return ",".join(f"{name}:{budget:.4f}" for name in names)
        middle = len(names) // 2
        return (f"({children(names[:middle], height - 1)}):{budget:.4f},"
                f"({children(names[middle:], height - 1)}):{budget:.4f}")

    def node(names: list[str], height: int, label: str) -> str:
        """带 clade 名字的节点。"""
        return f"({children(names, height)}){label}"

    wanted_node = node(wanted, levels - 2, "wanted")
    near_node = node(near, levels - 2, "near")
    wanted_near_node = f"({wanted_node}:{budget:.4f},{near_node}:{budget:.4f})wanted_near"
    parts = [f"{wanted_near_node}:{budget:.4f}"]
    for label, names in far_groups:
        parts.append(f"{node(names, levels - 1, label)}:{budget:.4f}")
    return "(" + ",".join(parts) + ")root;"


def default_v0(seed: int = 13) -> Config:
    """8 taxa (2 wanted / 2 near / 4 far): 3 generations of 0.02, so depth 0.06.

    8 = 2**3 is the smallest balanced tree with a nested wanted_near clade, hence
    the smallest preset.  v1 (16 = 2**4) and v2 (32 = 2**5) continue the ladder.

    中文说明：v0：8 个物种（2 wanted / 2 near / 4 far），3 代 × 每代 0.02，树深 0.06。

    8 = 2³ 是"能容纳嵌套 wanted_near 的最小平平衡树"，所以 v0 用 8 个物种；
    v1 = 16 = 2⁴、v2 = 32（但拆成 4 个根子节点）延续这个阶梯。
    """
    wanted = [f"t{i:02d}" for i in range(0, 2)]
    near = [f"t{i:02d}" for i in range(2, 4)]
    far = [f"t{i:02d}" for i in range(4, 8)]
    generations, per_generation = 3, 0.02
    newick = _uniform_tree(generations, per_generation, wanted, near, [("far", far)])
    target = place_blocks(
        make_gene("GENE", exon_lengths=[400, 449, 150], intron_lengths=[250, 250]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[200, 299, 200], intron_lengths=[150, 150])
    bg2 = make_gene("BG2", exon_lengths=[200, 299, 200], intron_lengths=[150, 150])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v1(seed: int = 13) -> Config:
    """16 taxa (4 wanted / 4 near / 8 far): 4 generations of 0.03, so depth 0.12.

    Balanced binary tree: every tip is four branching steps below the root and
    every step carries the same mutation budget (0.03).

    中文说明：v1：16 个物种（4 / 4 / 8），4 代 × 每代 0.03，树深 0.12。

    平衡二叉树：每个末端都在根下方 4 条边处，每条边的预算是 0.03。
    """
    wanted = [f"t{i:02d}" for i in range(0, 4)]
    near = [f"t{i:02d}" for i in range(4, 8)]
    far = [f"t{i:02d}" for i in range(8, 16)]
    generations, per_generation = 4, 0.03
    newick = _uniform_tree(generations, per_generation, wanted, near, [("far", far)])
    target = place_blocks(
        make_gene("GENE", exon_lengths=[1200, 1350, 450], intron_lengths=[400, 500]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    bg2 = make_gene("BG2", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v2(seed: int = 13) -> Config:
    """32 taxa (8 wanted / 8 near / 16 far): 4 generations of 0.03, so depth 0.12.

    Same generations, same per-generation budget and same gene lengths as v1, so
    v1 -> v2 changes exactly one thing: the number of taxa (16 -> 32).  The extra
    taxa are all outside the scope, which is the point of the scaling axis.

    The 32 tips are split over four root children (wanted_near + three far
    clades of 8), because a uniform-generation tree has 2**k tips per subtree:
    two root children of 16 would force wanted_near to have 16 species, and
    "all 16 exact" is then far too strict for any guide to survive.

    中文说明：v2：32 个物种（4 wanted / 4 near + 3 个 scope 外 clade 各 8），4 代 × 每代 0.03。

    与 v1 的代数、每代预算、基因长度完全相同，**唯一差别是物种数**（16 → 32，
    多出来的物种全在 scope 外），所以它是"规模"这个轴上的对照点。

    32 个末端分在**四个根子节点**下（wanted_near + 三个 scope 外 clade 各 8），
    因为"代数相同"要求每个子树恰好 2^k 个叶子：若硬拆成两个各 16 的子节点，
    wanted_near 就要 16 个物种，"全部精确命中"会严到没有任何 guide 能通过。
    """
    wanted = [f"t{i:02d}" for i in range(0, 4)]
    near = [f"t{i:02d}" for i in range(4, 8)]
    far_a = [f"t{i:02d}" for i in range(8, 16)]
    far_b = [f"t{i:02d}" for i in range(16, 24)]
    far_c = [f"t{i:02d}" for i in range(24, 32)]
    generations, per_generation = 4, 0.03
    newick = _uniform_tree(generations, per_generation, wanted, near,
                           [("far_a", far_a), ("far_b", far_b), ("far_c", far_c)])
    far = far_a + far_b + far_c
    target = place_blocks(
        make_gene("GENE", exon_lengths=[1200, 1350, 450], intron_lengths=[400, 500]),
        BLOCK_PLAN,
        random.Random(f"{seed}|blocks|GENE"),
    )
    bg1 = make_gene("BG1", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    bg2 = make_gene("BG2", exon_lengths=[800, 901, 300], intron_lengths=[300, 300])
    return Config(
        seed=seed,
        groups={"wanted": tuple(wanted), "near": tuple(near), "far": tuple(far)},
        newick=newick,
        genes=(target, bg1, bg2),
        target_gene="GENE",
        scopes={
            "wanted": tuple(wanted),
            "wanted_near": tuple(wanted + near),
            "single": (wanted[0],),
        },
        generations=generations,
        per_generation=per_generation,
    )


def default_v3(seed: int = 13) -> Config:
    """v1 with 30 planted similar copies instead of 3.

    The `similar_copy_mismatches` cycle is (0, 1, 2), so 30 copies give ten
    copies at each d.  The d=0 copies are planted from guides the rule would
    otherwise call positive (see `scenarios.would_be_positive_sources`), so they
    convert about ten would-be positives into negatives - that is what gives the
    "other gene" term of the rule something to decide.

    中文说明：v3：在 v1 基础上把"植入相似拷贝"从 3 份加到 30 份（其余完全相同）。

    错配按 (0, 1, 2) 循环，所以 30 份 = 每档 10 份。d=0 的拷贝优先从
    "按规则本来会被判为正样本"的 guide 中选（见 scenarios.would_be_positive_sources），
    这样它们才会把本可通过的候选变成负样本——"其他基因脱靶"这一项也就有了可判的余地。
    """
    from dataclasses import replace as _replace

    return _replace(default_v1(seed), n_similar_copies=30)


# 四套预设：名字 → 构造函数
PRESETS = {"v0": default_v0, "v1": default_v1, "v2": default_v2, "v3": default_v3}


def save_config(config: Config, path: Path) -> None:
    """把参数快照写成 config.json。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(config.to_json(), indent=2) + "\n", encoding="utf-8", newline="\n")
