"""Progressive mutation along the tree (substitutions, then indels).

Per branch, in this order:

1. substitutions
     lambda = branch_length * sum(weights)
     K      ~ Poisson(lambda)
     K distinct positions drawn without replacement, probability
     proportional to the local weight, then for each position one of the
     three alternative bases chosen uniformly among the *legal* ones
     (a base is illegal when it would create TAA/TAG/TGA).
   Positions are drawn without replacement so that K equals the number of
   changed sites; the legal-base draw keeps the positional weighting exact.

2. indels
     lambda = branch_length * rho * sum(indel weights)
     each event samples position / type / length and is redrawn while illegal
     (frameshift in an exon, exon below the minimum length, stop codon,
     crossing an exon or block boundary).

No label is produced here; the caller only gets sequences and statistics.

中文说明：沿树做"渐进突变"：先替换，再插入删除。

每条枝（从父节点到子节点）按固定顺序做两件事：

1. 替换
     期望数 lambda = 枝长 × 该枝所有位置权重之和
     抽 K ~ 泊松(lambda)
     按权重**无放回**抽 K 个不同位置（权重由区域类型决定）
     每个位置在"另外三种碱基"里等概率选一个，但只从**合法**碱基里选
     （会产生 TAA/TAG/TGA 的碱基不合法，只在编码区生效）
   无放回保证 K 就等于"真正改变的位点数"；合法碱基抽样不改变位置分布。

2. 插入删除
     期望数 lambda = 枝长 × rho × 权重之和
     每个事件抽位置/类型/长度，若违规就重抽：
       外显子里的移码（只允许 3/6 bp）、外显子被删到低于最短长度、
       产生终止密码子、跨越外显子或区块边界、落进保守区块。

这里**不产生任何标签**：调用方只拿到序列与统计。
"""

from __future__ import annotations

import bisect
import itertools
import math
import random
from collections import deque
from dataclasses import dataclass

from .config import Config, GeneSpec
from .regions import rate_for
from .tree import Node, leaf_names

BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}
MAX_REDRAWS = 1000          # 单个 indel 事件最多重抽多少次


# --------------------------------------------------------------------------- #
# 基因组状态
# --------------------------------------------------------------------------- #
@dataclass
class Genome:
    """一个物种（或树上一个节点）的基因组快照。

    seq         : 序列本身（bytearray，便于原地修改）
    intervals   : 每个外显子的 [起, 止)，随 indel 变化
    blocks      : 区块列表，元素是 (起, 止, 类型, clade)，随 indel 平移
    posmap      : "祖先序列第 i 个位置" 现在在哪个位置；被删除记 -1
    """

    seq: bytearray
    intervals: list[tuple[int, int]]
    blocks: list[tuple[int, int, str, str]]   # (起, 止, 类型, clade)
    posmap: list[int]

    def copy(self) -> "Genome":
        """深拷贝一份，供子节点继续演化（父节点的状态不能被子节点改动）。"""
        return Genome(bytearray(self.seq), list(self.intervals), list(self.blocks), list(self.posmap))


def random_sequence(length: int, gc: float, rng: random.Random) -> bytearray:
    """按给定 GC 含量随机生成一条 DNA。"""
    p_gc = gc / 2.0
    p_at = (1.0 - gc) / 2.0
    weights = [p_at, p_gc, p_gc, p_at]  # A C G T
    return bytearray("".join(rng.choices(BASES, weights=weights, k=length)), encoding="ascii")


def repair_stops(seq: bytearray, gene: "GeneSpec", rng: random.Random) -> int:
    """Make every codon of the CDS non-stop (the ancestor must be a coding gene).

    中文说明：把祖先序列编码区里的终止密码子修成非终止（祖先必须是能编码的基因）。

    做法：逐密码子检查，命中终止密码子就改第三个碱基（同义位，代价最小），
    返回修复的密码子个数——这个数字会写进 meta.json，供自检核对。
    """
    positions: list[int] = []
    for start, end in gene.exons:
        positions.extend(range(start, end))
    fixed = 0
    for start in range(0, len(positions) - 2, 3):
        codon_positions = positions[start:start + 3]
        codon = "".join(chr(seq[pos]) for pos in codon_positions)
        if codon not in STOPS:
            continue
        third = codon_positions[2]
        current = chr(seq[third])
        options = [base for base in BASES
                   if base != current and (codon[:2] + base) not in STOPS]
        if options:
            seq[third] = ord(rng.choice(options))
            fixed += 1
    return fixed


def cds_layout(genome: Genome) -> tuple[bytearray, list[int]]:
    """把各外显子拼成 CDS（编码序列），并返回每个外显子在 CDS 上的起点。"""
    cds = bytearray()
    offsets = []
    for start, end in genome.intervals:
        offsets.append(len(cds))
        cds += genome.seq[start:end]
    return cds, offsets


def gene_to_cds(genome: Genome, pos: int, offsets: list[int]) -> int | None:
    """把"基因坐标"换算成"CDS 坐标"；落在内含子里返回 None。"""
    for (start, end), offset in zip(genome.intervals, offsets):
        if start <= pos < end:
            return offset + (pos - start)
    return None


def stop_at(cds: bytearray, index: int, base: str) -> bool:
    """Would replacing *base* at *index* turn the codon into a stop?

    中文说明：把 CDS 第 index 位换成 base 之后，该密码子会不会变成终止密码子？"""
    start = (index // 3) * 3
    codon = bytearray(cds[start:start + 3])
    codon[index - start] = ord(base)
    return codon.decode("ascii") in STOPS


def has_stop(cds: bytearray) -> bool:
    """CDS 里是否含有终止密码子（自检与 indel 校验都用它）。"""
    for start in range(0, len(cds) - 2, 3):
        if cds[start:start + 3].decode("ascii") in STOPS:
            return True
    return False


# --------------------------------------------------------------------------- #
# 抽样工具
# --------------------------------------------------------------------------- #
def poisson(rng: random.Random, lam: float) -> int:
    """泊松抽样：小 lambda 用乘积法，大 lambda 用正态近似（足够精确）。"""
    if lam <= 0:
        return 0
    if lam > 40:  # 正态近似
        value = int(round(rng.gauss(lam, math.sqrt(lam))))
        return max(value, 0)
    limit = math.exp(-lam)
    count, product = 0, 1.0
    while True:
        count += 1
        product *= rng.random()
        if product <= limit:
            return count - 1


def weighted_positions(rng: random.Random, weights: list[float], count: int) -> list[int]:
    """Draw *count* distinct indices, probability proportional to weight.

    O(count * log L): one cumulative array per call, then rejection on repeats.
    Unlike the previous O(count * L) scan this stays cheap at v1 scale.

    中文说明：按权重抽 count 个**互不相同**的位置，概率正比于权重。

    做法：每次调用先算累积权重（O(L)），再用二分查找定位（每次 O(log L)），
    重复位置直接重抽。整体 O(count·log L)，在 16 物种规模下开销可以忽略。
    """
    length = len(weights)
    cumulative = list(itertools.accumulate(weights))
    total = cumulative[-1]
    if total <= 0:
        return []
    # 最多只能抽到"权重>0 的位置数"个
    count = min(count, sum(1 for w in weights if w > 0))
    chosen: list[int] = []
    used: set[int] = set()
    attempts = 0
    limit = count * 50 + 100
    while len(chosen) < count and attempts < limit:
        attempts += 1
        target = rng.random() * total
        index = bisect.bisect_right(cumulative, target)
        if index >= length:
            index = length - 1
        if weights[index] <= 0 or index in used:
            continue
        used.add(index)
        chosen.append(index)
    return chosen


# --------------------------------------------------------------------------- #
# 当前基因组上每个位置的权重
# --------------------------------------------------------------------------- #
def genome_weights(genome: Genome, membership: dict[str, bool], terminal: bool,
                   intron_rate: float) -> list[float]:
    """Per-position weights; *membership* says, per clade name, whether this
    branch lies entirely inside that clade.

    中文说明：算出每个位置的突变权重（倍数）。

    membership : 每个 clade 名字 → 这条枝是否整个落在该 clade 内部
    terminal   : 这条枝是否末端枝
    内含子再乘 intron_rate（默认 4 倍），体现"非编码区变化更快"。
    """
    length = len(genome.seq)
    exonic = [False] * length
    kind = ["neutral"] * length
    clade = ["wanted"] * length
    # 先标出哪些位置在外显子里
    for start, end in genome.intervals:
        for pos in range(start, min(end, length)):
            exonic[pos] = True
    # 再把区块的类型与所属 clade 覆盖上去
    for span in genome.blocks:
        start, end, block_kind, block_clade = span[0], span[1], span[2], span[3]
        for pos in range(start, min(end, length)):
            kind[pos] = block_kind
            clade[pos] = block_clade
    out = [0.0] * length
    for pos in range(length):
        weight = rate_for(kind[pos], membership.get(clade[pos], False), terminal)
        if not exonic[pos]:
            weight *= intron_rate
        out[pos] = weight
    return out


# --------------------------------------------------------------------------- #
# 替换
# --------------------------------------------------------------------------- #
def apply_substitutions(genome: Genome, weights: list[float], count: int,
                        rng: random.Random, stats: dict, guard_stops: bool = True) -> None:
    """执行 count 次替换（位置已按权重抽好），并把统计写进 stats。"""
    cds, offsets = cds_layout(genome)
    positions = weighted_positions(rng, weights, count)
    for pos in positions:
        index = gene_to_cds(genome, pos, offsets)
        current = genome.seq[pos:pos + 1].decode("ascii")
        options = [base for base in BASES if base != current]
        if index is None or not guard_stops:
            # 内含子（或在做"关掉终止密码子保护"的实验）：四种碱基里随便换
            legal = options
        else:
            # 编码区：只保留不会造成终止密码子的碱基
            legal = [base for base in options if not stop_at(cds, index, base)]
        if not legal:
            stats["skipped"] += 1
            continue
        base = rng.choice(legal)
        genome.seq[pos] = ord(base)
        if index is not None:
            cds[index] = ord(base)
        stats["applied"] += 1
        stats["distinct_sites"] = stats.get("distinct_sites", 0) + 1


# --------------------------------------------------------------------------- #
# 插入删除
# --------------------------------------------------------------------------- #
def _region_of(genome: Genome, pos: int) -> tuple[str, int] | None:
    """某个位置属于哪个外显子/内含子（返回 ("exon"/"intron", 序号)）。"""
    for index, (start, end) in enumerate(genome.intervals):
        if start <= pos < end:
            return "exon", index
    for index, (start, end) in enumerate(_introns(genome)):
        if start <= pos < end:
            return "intron", index
    return None


def _introns(genome: Genome) -> list[tuple[int, int]]:
    """由相邻外显子之间的空隙推出内含子区间。"""
    spans = []
    previous_end = None
    for start, end in genome.intervals:
        if previous_end is not None:
            spans.append((previous_end, start))
        previous_end = end
    return spans


CONSERVED = ("clade_conserved", "shared_outside")


def _touches_conserved(genome: Genome, pos: int, length: int, kind: str) -> bool:
    """Indels are depleted inside conserved elements (purifying selection).

    Letting a single 3 bp event land in a 100 bp conserved block destroys the
    signal the block exists for: every 20-mer downstream of the event shifts and
    stops matching across species.  Indels therefore stay in neutral sequence
    and in the hypervariable `taxon_specific` blocks.

    中文说明：这个 indel 是否碰到保守区块（碰到就拒绝）。

    理由：一个 3 bp 事件落在 100 bp 的保守区块里，会让该事件下游所有 20-mer 错位，
    区块立刻失去"跨物种一致"的判别力。indel 因此只允许出现在中性序列与
    高变的 taxon_specific 区块里（相当于"保守元件里 indel 被纯化选择淘汰"）。
    """
    end = pos if kind == "ins" else pos + length
    for span in genome.blocks:
        if span[2] not in CONSERVED:
            continue
        if pos <= span[1] and span[0] <= end:
            return True
    return False


def _block_ok(genome: Genome, pos: int, length: int, kind: str) -> bool:
    """Indel rules around blocks.

    A deletion must stay strictly inside a single block (so the block can shrink
    but never vanish, which would make the gene model and the data disagree);
    an insertion may not start on a block boundary.

    中文说明：indel 与区块边界的规则。

    删除必须**完整落在一个区块内部**：区块可以被缩短，但不能被删没
    （否则基因模型与数据会互相矛盾）；插入则不允许从区块边界上开始。
    不与任何区块相交时一律允许。
    """
    if kind == "ins":
        for span in genome.blocks:
            start, end = span[0], span[1]
            if start <= pos < end:
                return start < pos < end
        return True
    for span in genome.blocks:
        start, end = span[0], span[1]
        if start < pos + length and pos < end:  # 两段区间相交
            return start < pos and pos + length < end
    return True


def _would_stop(genome: Genome, pos: int, length: int, kind: str, payload: str) -> bool:
    """试做一次 indel，看看会不会在编码区引入终止密码子（不真的改动基因组）。"""
    trial = Genome(bytearray(genome.seq), list(genome.intervals), list(genome.blocks), list(genome.posmap))
    if kind == "ins":
        trial.seq[pos:pos] = bytearray(payload, encoding="ascii")
    else:
        del trial.seq[pos:pos + length]
    trial.intervals = _adjust_spans(genome.intervals, pos, length, kind)
    cds, _ = cds_layout(trial)
    return has_stop(cds)


def _adjust_spans(spans, pos: int, length: int, mode: str):
    """indel 之后平移/裁剪所有区间（外显子与区块共用同一个函数）。

    删除：完全在左边的区间不动；完全在右边的整体左移；跨越删除点的收缩。
    插入：完全在右边（起点 ≥ 插入点）的整体右移；跨插入点的拉长。
    """
    out = []
    for span in spans:
        start, end = span[0], span[1]
        rest = tuple(span[2:])          # 区块会带额外字段（类型、clade），原样保留
        if mode == "del":
            if end <= pos:
                new = (start, end)
            elif start >= pos + length:
                new = (start - length, end - length)
            else:
                new_start = start if start < pos else pos
                new_end = end - length if end > pos + length else pos
                new = (new_start, new_end)
            if new[1] <= new[0]:
                continue                # 区间被删空就丢弃
        else:
            if start >= pos:
                new = (start + length, end + length)
            elif start < pos < end:
                new = (start, end + length)
            else:
                new = (start, end)
        out.append((new[0], new[1]) + rest)
    return out


def _update_posmap(genome: Genome, pos: int, length: int, mode: str) -> None:
    """同步"祖先位置 → 当前位置"的映射：删除记 -1，插入把后面的位置整体后移。"""
    if mode == "del":
        for index, current in enumerate(genome.posmap):
            if current < 0:
                continue
            if pos <= current < pos + length:
                genome.posmap[index] = -1
            elif current >= pos + length:
                genome.posmap[index] = current - length
    else:
        for index, current in enumerate(genome.posmap):
            if current >= pos:
                genome.posmap[index] = current + length


def apply_indels(genome: Genome, membership: dict[str, bool], terminal: bool,
                 branch_length: float, rng: random.Random, cfg: Config, stats: dict) -> list[dict]:
    """在这条枝上执行若干个 indel（数量先按泊松抽定），返回实际发生的事件列表。

    每个事件都会检查合法性与边界；违规就重抽，重抽次数用尽则记一次 dropped。
    统计里同时按"外显子/内含子"和"区块类型"分类，供自检核对 indel 密度。
    """
    weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
    lam = branch_length * cfg.rho_indel * sum(weights)
    count = poisson(rng, lam)
    stats["k"] = count            # 本枝抽到的事件数（不是 applied + dropped）
    events: list[dict] = []
    for _ in range(count):
        for _attempt in range(MAX_REDRAWS):
            positions = weighted_positions(rng, weights, 1)
            if not positions:
                break
            pos = positions[0]
            region = _region_of(genome, pos)
            if region is None:
                continue
            where, index = region
            kind = "ins" if rng.random() < 0.5 else "del"
            if where == "exon":
                if not cfg.indel_exons:
                    stats["rejected_policy"] = stats.get("rejected_policy", 0) + 1
                    continue
                length = rng.choice([3, 6])          # 外显子只允许帧内 indel
                start, end = genome.intervals[index]
                if not (start < pos < end):
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
                if kind == "del" and not (pos + length < end):
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
                if end - start - (length if kind == "del" else 0) < cfg.min_exon_len:
                    stats["rejected_len"] = stats.get("rejected_len", 0) + 1
                    continue
                if _touches_conserved(genome, pos, length, kind):
                    stats["rejected_conserved"] = stats.get("rejected_conserved", 0) + 1
                    continue
            else:
                length = rng.choice([1, 2, 3, 4, 5, 6, 7, 8])   # 内含子允许 1–8 bp
                start, end = _introns(genome)[index]
                if not (start <= pos < end):
                    continue
                if kind == "del" and pos + length > end:
                    stats["rejected_boundary"] = stats.get("rejected_boundary", 0) + 1
                    continue
            if not _block_ok(genome, pos, length, kind):
                stats["rejected_block"] = stats.get("rejected_block", 0) + 1
                continue
            payload = "".join(rng.choice(BASES) for _ in range(length))
            if where == "exon" and _would_stop(genome, pos, length, kind, payload):
                stats["rejected_stop"] = stats.get("rejected_stop", 0) + 1
                continue
            # ---- 通过所有检查，真正执行 ----
            block_kind = "neutral"
            for span in genome.blocks:
                if span[0] <= pos < span[1]:
                    block_kind = span[2]
                    break
            if kind == "ins":
                genome.seq[pos:pos] = bytearray(payload, encoding="ascii")
            else:
                del genome.seq[pos:pos + length]
            genome.intervals = _adjust_spans(genome.intervals, pos, length, kind)
            genome.blocks = _adjust_spans(genome.blocks, pos, length, kind)
            _update_posmap(genome, pos, length, kind)
            events.append({"pos": pos, "length": length, "kind": kind, "region": f"{where}{index + 1}"})
            stats["applied"] = stats.get("applied", 0) + 1
            stats[kind] = stats.get(kind, 0) + 1
            stats.setdefault("by_region", {}).setdefault(f"{where}{index + 1}", 0)
            stats["by_region"][f"{where}{index + 1}"] += 1
            stats.setdefault("by_block", {}).setdefault(block_kind, 0)
            stats["by_block"][block_kind] += 1
            # 序列长度变了，权重数组要重算，后续事件才按新坐标抽位置
            weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
            break
        else:
            stats["dropped"] = stats.get("dropped", 0) + 1
    return events


# --------------------------------------------------------------------------- #
# 顶层流程
# --------------------------------------------------------------------------- #
def evolve_gene(gene: GeneSpec, root: Node, cfg: Config) -> dict:
    """把一个基因沿整棵树演化一遍，返回所有节点的基因组与统计。

    从上往下逐枝推进（广度优先）：父节点已经算好，子节点在父节点副本上继续突变。
    每条枝使用**独立的随机数流**，种子是"总种子|基因|枝名"，所以可复现，
    也保证某条枝的随机数不会影响其他枝。
    """
    from .config import clade_taxa

    # 祖先序列：随机生成，并修掉编码区里的终止密码子
    rng_root = random.Random(f"{cfg.seed}|{gene.name}|root")
    ancestor = random_sequence(gene.length, cfg.gc, rng_root)
    repaired = repair_stops(ancestor, gene, rng_root)

    # 每个 clade_conserved 区块对应的物种集合，用来判断"这条枝是否在 clade 内"
    clades = {block.clade for block in gene.blocks if block.kind == "clade_conserved"}
    clade_sets = {name: set(clade_taxa(cfg, name)) for name in clades}

    genomes: dict[str, Genome] = {
        root.name: Genome(ancestor, list(gene.exons),
                          [(b.start, b.end, b.kind, b.clade) for b in gene.blocks],
                          list(range(gene.length)))
    }
    stats = {
        "subs": {"k": 0, "applied": 0, "skipped": 0, "by_branch": {}},
        "indels": {"k": 0, "applied": 0, "ins": 0, "del": 0, "dropped": 0,
                   "rejected_stop": 0, "rejected_len": 0, "rejected_block": 0,
                   "rejected_boundary": 0, "rejected_policy": 0,
                   "rejected_conserved": 0, "by_block": {}, "by_branch": {}},
    }
    queue = deque([root])
    while queue:
        node = queue.popleft()
        for child in node.children:
            rng = random.Random(f"{cfg.seed}|{gene.name}|{child.name}")
            genome = genomes[node.name].copy()          # 从父节点复制一份再演化
            below = leaf_names(child)                    # 这条枝底下所有物种
            membership = {name: below <= taxa for name, taxa in clade_sets.items()}
            terminal = child.is_leaf
            weights = genome_weights(genome, membership, terminal, cfg.intron_rate)
            # ---- 第一步：替换 ----
            lam = child.length * sum(weights)
            count = poisson(rng, lam)
            sub_stats = {"k": count, "applied": 0, "skipped": 0, "distinct_sites": 0}
            apply_substitutions(genome, weights, count, rng, sub_stats, guard_stops=cfg.stop_guard)
            # ---- 第二步：插入删除 ----
            indel_stats: dict = {}
            events = apply_indels(genome, membership, terminal, child.length, rng, cfg, indel_stats)
            genomes[child.name] = genome
            # ---- 累计统计 ----
            stats["subs"]["k"] += count
            stats["subs"]["applied"] += sub_stats["applied"]
            stats["subs"]["skipped"] += sub_stats["skipped"]
            stats["subs"]["by_branch"][child.name] = sub_stats
            stats["indels"]["k"] += indel_stats.get("k", 0)
            for key in ("applied", "ins", "del", "dropped", "rejected_stop", "rejected_len",
                        "rejected_block", "rejected_boundary", "rejected_policy",
                        "rejected_conserved"):
                stats["indels"][key] += indel_stats.get(key, 0)
            for block_kind, value in indel_stats.get("by_block", {}).items():
                stats["indels"].setdefault("by_block", {}).setdefault(block_kind, 0)
                stats["indels"]["by_block"][block_kind] += value
            stats["indels"]["by_branch"][child.name] = {"events": events, **indel_stats}
            queue.append(child)
    return {
        "gene": gene.name,
        "genomes": genomes,
        "stats": stats,
        "ancestor_stops_repaired": repaired,
        "lengths": {name: len(genome.seq) for name, genome in genomes.items()},
        "exons": {name: list(genome.intervals) for name, genome in genomes.items()},
        "blocks": {name: [list(span) for span in genome.blocks] for name, genome in genomes.items()},
        "posmaps": {name: list(genome.posmap) for name, genome in genomes.items()},
    }


def evolve_all(cfg: Config) -> dict:
    """把所有基因各演化一遍，返回 {根节点, 各基因结果}。"""
    from .tree import parse_newick

    root = parse_newick(cfg.newick)
    return {
        "root": root,
        "genes": {gene.name: evolve_gene(gene, root, cfg) for gene in cfg.genes},
    }
