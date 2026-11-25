"""Exon records: the dataset's sequence records and the builder that makes them.

The generator turns the evolved genomes into one record per (taxon, gene, exon);
both the writer (`Project13_generating.io`) and the reference scan (`Project13_generating.refscan.scan`) consume this
record type, so it lives on the generation side.

中文说明：外显子记录 = 数据集里的"每条序列"，以及把演化结果切成这种记录的构造器。
生成器负责产出它们；`Project13_generating.io` 的读写与 `Project13_generating.refscan.scan` 的枚举都用同一个记录类型。
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Exon:
    """一条外显子记录（一个物种、一个基因、一个外显子）。"""

    taxon: str          # 物种名，例如 t00
    gene: str           # 基因名，例如 GENE
    index: int          # 外显子序号，从 1 开始
    cds_start: int      # 该外显子在 CDS（拼接后的编码序列）上的起点
    sequence: str       # 序列本身


def exon_records(evolved: dict, cfg) -> list[Exon]:
    """Split every evolved gene into exon records with CDS offsets.

    中文说明：把演化结果切成"外显子记录"，并给每条记录标上 CDS 起点。
    只输出末端物种（wanted / near / far 三组）；树上的内部节点永远不会被写成数据。
    """
    out: list[Exon] = []
    for gene_name, result in evolved["genes"].items():
        for taxon, genome in sorted(result["genomes"].items()):
            if taxon not in cfg.groups["wanted"] + cfg.groups["near"] + cfg.groups["far"]:
                continue  # 内部节点的序列只用于演化，不进入数据集
            cds_offset = 0
            for index, (start, end) in enumerate(genome.intervals):
                sequence = bytes(genome.seq[start:end]).decode("ascii")
                out.append(Exon(taxon, gene_name, index + 1, cds_offset, sequence))
                cds_offset += end - start      # 下一个外显子的 CDS 起点后移
    return out
