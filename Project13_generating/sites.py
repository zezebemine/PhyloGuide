"""SpCas9 site enumeration shared by the generator and the reference scan.

The generator needs it to find "would-be positive" guides before planting
similar copies; the reference scan needs it to build `sites.tsv`.  Keeping the
enumeration here (on the generation side) avoids the two sides importing each
other.

中文说明：SpCas9 位点枚举，生成侧与穷举扫描共用。
生成器埋"相似拷贝"前要先找"本来会判正"的 guide；穷举扫描要用它生成 sites.tsv。
放在生成侧，避免两边互相 import。
"""

from __future__ import annotations

from dataclasses import dataclass

from .records import Exon

COMPLEMENT = str.maketrans("ACGT", "TGCA")

# 远端 8 nt：允许出现 ≤d 个错配
PAM_DISTAL = 8
# 近端 12 nt：必须完全一致，否则不算命中
PAM_PROXIMAL = 12
# hits.tsv 里收录的最大错配数（d=0/1/2）
MAX_DISTAL = 2


def revcomp(sequence: str) -> str:
    """反向互补：用于把负链上读到的序列换算成正链方向。"""
    return sequence.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Site:
    """某个物种、某个基因、某条链上的一次 PAM 位点出现。"""

    spacer: str         # 20 nt guide（负链已转成正链方向）
    pam: str            # 3 nt PAM（负链已转成反向互补）
    strand: str         # "+" 或 "-"
    taxon: str          # 物种名
    gene: str           # 基因名
    exon: int           # 外显子序号
    chrom_start: int    # 23 bp 窗口在"基因坐标"上的起点
    cds_coord: int      # 23 bp 窗口在"CDS 坐标"上的起点
    spacer_start: int   # spacer（20 nt）在 CDS 上的起点
    spacer_end: int     # spacer（20 nt）在 CDS 上的终点（半开区间）


def enumerate_sites(exons: list[Exon]) -> list[Site]:
    """穷举两条链上的所有 PAM 位点。

    正链：窗口最后一个碱基之后是 "GG"（即 PAM 为 NGG）。
    负链：窗口开头是 "CC"（即反向互补的 NGG 在另一条链上）。
    索引到 `len(seq) - 22` 为止，保证窗口至少 23 bp。
    """
    sites: list[Site] = []
    for exon in exons:
        seq = exon.sequence
        last = len(seq) - 22
        for i in range(max(last, 0)):
            # ---- 正链：seq[i:i+23] 的第 22、23 位（0 起）是 G、G ----
            if seq[i + 21:i + 23] == "GG":
                sites.append(Site(
                    spacer=seq[i:i + 20],
                    pam=seq[i + 20:i + 23],
                    strand="+",
                    taxon=exon.taxon,
                    gene=exon.gene,
                    exon=exon.index,
                    chrom_start=i,
                    cds_coord=exon.cds_start + i,
                    spacer_start=exon.cds_start + i,
                    spacer_end=exon.cds_start + i + 20,
                ))
            # ---- 负链：窗口前两位是 C、C（等于另一条链上的 NGG）----
            if seq[i] == "C" and seq[i + 1] == "C":
                body = seq[i + 3:i + 23]
                sites.append(Site(
                    spacer=revcomp(body),
                    pam=revcomp(seq[i:i + 3]),
                    strand="-",
                    taxon=exon.taxon,
                    gene=exon.gene,
                    exon=exon.index,
                    chrom_start=i,
                    cds_coord=exon.cds_start + i,
                    spacer_start=exon.cds_start + i + 3,
                    spacer_end=exon.cds_start + i + 23,
                ))
    return sites
