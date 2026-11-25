"""Controlled situations: "similar sequence" copies in a background gene.

The brief asks for "additional genes containing similar sequences to simulate
potential off-target sites".  Unrelated background sequence cannot contain a
homologous 20-mer by chance, so this situation has to be placed on purpose.

Design choices
--------------
* The copy is length preserving: 23 existing bp of a background exon are
  replaced by ``spacer + TGG``.  No coordinate bookkeeping is needed and the
  reading frame of the background gene is preserved.
* Mismatches (if any) are placed in the **PAM-distal 8 nt** only, so the
  PAM-proximal 12 nt stay identical and the copy is a real hit under the
  labelling rule (exact copy -> d=0, one/two substitutions -> d=1/d=2).
* A scenario records what was placed, never whether it is good or bad.

中文说明：受控情形——在背景基因里植入"相似序列"，制造"其他基因脱靶"的局面。

题面要求"额外的、含有相似序列的基因，用来模拟潜在脱靶位点"。随机的背景序列
不可能碰巧含有一个同源 20-mer，所以这个局面必须**刻意埋进去**。

设计取舍
--------
* 拷贝是**等长替换**：把背景外显子里已有的 23 bp 换成 `spacer + TGG`。
  不需要额外的坐标记账，也不会破坏背景基因的读框。
* 若有错配，只放在**PAM 远端 8 nt**里，近端 12 nt 保持完全一致，
  这样这份拷贝在判定规则下就是一次真正的命中：完全一致 → d=0，一个/两个替换 → d=1/d=2。
* 清单只记录"埋了什么、埋在哪"，**绝不记录好坏**；好坏由扫描 + 规则算。
"""

from __future__ import annotations

import random
from dataclasses import dataclass

from .config import Config
from .evolve import Genome, cds_layout, has_stop
from .records import exon_records
from .sites import PAM_DISTAL, enumerate_sites

# 拷贝里 PAM 固定写成 TGG（即 NGG 的一种），保证它在规则下是可识别的位点
PAM_TAIL = "TGG"


@dataclass
class Copy:
    """一份已植入的相似拷贝。"""

    id: str                                    # 编号，例如 sc1
    source_gene: str                           # 源基因（永远是目标基因）
    source_spacer: str                         # 源 guide 序列
    dest_gene: str                             # 目标（背景）基因
    mismatches: int                            # 远端错配数（0/1/2）
    payload: str                               # 实际写进去的 23 bp
    taxa: tuple[str, ...]                      # 在哪些物种里种了
    placed: dict[str, dict]                    # 物种 → {gene, exon, cds_start, chrom_start}

    def to_json(self) -> dict:
        """导出为 scenarios.json 的一项；只有局面，没有标签。"""
        return {
            "id": self.id,
            "kind": "similar_copy",
            "source_gene": self.source_gene,
            "source_spacer": self.source_spacer,
            "dest_gene": self.dest_gene,
            "mismatches": self.mismatches,
            "payload": self.payload,
            "taxa": list(self.taxa),
            "placed": self.placed,
            "note": "situation only; the label comes from scan + rules",
        }


def _mutate_distal(spacer: str, count: int, rng: random.Random) -> str:
    """在前 8 nt（PAM 远端）里随机挑 count 个位置换碱基，近端保持不动。"""
    if count <= 0:
        return spacer
    positions = rng.sample(range(PAM_DISTAL), count)
    bases = list(spacer)
    for pos in positions:
        options = [b for b in "ACGT" if b != bases[pos]]
        bases[pos] = rng.choice(options)
    return "".join(bases)


def _fits(genome: Genome, gene_pos: int, payload: str) -> bool:
    """试写一次拷贝，检查背景基因是否仍无终止密码子（不真正改动基因组）。"""
    trial = bytearray(genome.seq)
    trial[gene_pos:gene_pos + len(payload)] = bytearray(payload, encoding="ascii")
    trial_genome = Genome(trial, list(genome.intervals), list(genome.blocks), list(genome.posmap))
    cds, _ = cds_layout(trial_genome)
    return not has_stop(cds)


def would_be_positive_sources(sites, target: str, inside: set[str], outside: set[str]) -> list[str]:
    """Spacers that the rule would call positive *before* the copy is planted.

    A guide only matters as an off-target story if it was otherwise good: exact
    in every scope taxon and absent from everything outside the scope.  Copying
    one of those converts a would-be positive into a negative, which is the only
    way the "other gene" term of the rule can ever decide anything.

    中文说明：找出"在植入之前，按规则本来会被判为正样本"的 guide 序列。

    一个 guide 只有"本来是好 guide"时，拷走它才有意义：scope 内每个物种都精确出现、
    scope 外一个都没有。把这种 guide 复制到别的基因里，就等于把一个"本可通过"的
    候选变成负样本——这是"其他基因脱靶"这一项唯一能真正影响判定的方式。
    """
    occurrences: dict[str, set[str]] = {}
    for site in sites:
        if site.gene != target:
            continue
        occurrences.setdefault(site.spacer, set()).add(site.taxon)
    return sorted(spacer for spacer, taxa in occurrences.items()
                   if inside <= taxa and not (taxa & outside))


def apply_similar_copies(evolved: dict, cfg: Config) -> list[Copy]:
    """Replace 23 bp of a background exon by a copy of a target-gene site.

    中文说明：把目标基因里的若干 23 bp 窗口复制进背景基因，返回实际植入的拷贝与跳过记录。

    策略：
      1. 优先从"本来会判为正样本"的 guide 里取源序列（见 would_be_positive_sources）；
         取不够时，回退到"出现在 wanted 物种里的任意目标基因位点"。
      2. 每一份拷贝都种到**所有 wanted 物种**里（同一局面、多物种对照）。
      3. 若某个物种里找不到能放下的位置（长度不够、会造终止密码子、与已种拷贝重叠），
         就把这份拷贝记为"跳过"并写进清单——**绝不**只种一部分物种还假装成功。
    """
    if cfg.n_similar_copies <= 0:
        return []
    exons = exon_records(evolved, cfg)
    sites = enumerate_sites(exons)
    target = cfg.target_gene
    wanted = cfg.groups["wanted"]
    scope = tuple(cfg.scopes.get("wanted", wanted))
    backgrounds = [gene.name for gene in cfg.genes if gene.name != target]
    if not backgrounds:
        return []

    # ---- 选源序列：先"本来会通过"的，再用普通位点补足 ----
    every_taxon = {site.taxon for site in sites}
    inside, outside = set(scope), every_taxon - set(scope)
    primary = would_be_positive_sources(sites, target, inside, outside)
    fallback: list[str] = []
    seen = set(primary)
    for site in sites:
        if site.gene != target or site.taxon not in wanted or site.spacer in seen:
            continue
        seen.add(site.spacer)
        fallback.append(site.spacer)
    sources = primary + fallback
    if not sources:
        return [], [{"reason": "no target-gene site in a wanted taxon"}]
    rng = random.Random(f"{cfg.seed}|scenarios")

    copies: list[Copy] = []
    skipped: list[dict] = []
    occupied: dict[tuple[str, str], list[tuple[int, int]]] = {}   # 已占用区间，避免覆盖
    for index in range(cfg.n_similar_copies):
        spacer = sources[index % len(sources)]
        mismatches = cfg.similar_copy_mismatches[index % len(cfg.similar_copy_mismatches)]
        payload = _mutate_distal(spacer, mismatches, rng) + PAM_TAIL
        dest_gene = backgrounds[index % len(backgrounds)]     # 背景基因轮流用
        placed: dict[str, dict] = {}
        for taxon in wanted:
            genome = evolved["genes"][dest_gene]["genomes"][taxon]
            intervals = genome.intervals
            used = occupied.setdefault((taxon, dest_gene), [])
            for _attempt in range(200):
                start, end = intervals[rng.randrange(len(intervals))]
                if end - start <= len(payload) + 2:
                    continue
                pos = rng.randrange(start + 1, end - len(payload))
                # 与之前种下的拷贝重叠就换位置（否则会互相覆盖）
                if any(pos < stop and pos + len(payload) > begin for begin, stop in used):
                    continue
                # 不能因此造出终止密码子
                if not _fits(genome, pos, payload):
                    continue
                genome.seq[pos:pos + len(payload)] = bytearray(payload, encoding="ascii")
                used.append((pos, pos + len(payload)))
                exon_index = intervals.index((start, end))
                cds_offset = sum(e - s for s, e in intervals[:exon_index])
                placed[taxon] = {
                    "gene": dest_gene,
                    "exon": exon_index + 1,
                    "cds_start": cds_offset + (pos - start),
                    "chrom_start": pos,
                }
                break
        if len(placed) == len(wanted):
            copies.append(Copy(
                id=f"sc{index + 1}",
                source_gene=target,
                source_spacer=spacer,
                dest_gene=dest_gene,
                mismatches=mismatches,
                payload=payload,
                taxa=tuple(wanted),
                placed=placed,
            ))
        else:
            # 没有在每个 wanted 物种里都种成功：整份记为跳过，并说明缺了谁
            missing = [taxon for taxon in wanted if taxon not in placed]
            skipped.append({
                "id": f"sc{index + 1}",
                "reason": "no room for the copy in every wanted taxon",
                "missing": missing,
                "mismatches": mismatches,
            })
    return copies, skipped


def as_json(copies: list[Copy], skipped: list[dict] | None = None) -> dict:
    """把植入结果写成 scenarios.json：只有局面清单，没有标签。"""
    return {
        "note": "situations only - no labels; labels are derived by scan + rules",
        "items": [copy.to_json() for copy in copies],
        "skipped": list(skipped or []),
    }
