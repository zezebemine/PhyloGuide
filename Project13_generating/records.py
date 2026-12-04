
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Exon:

    taxon: str
    gene: str
    index: int
    cds_start: int
    sequence: str


def exon_records(evolved: dict, cfg) -> list[Exon]:
    out: list[Exon] = []
    for gene_name, result in evolved["genes"].items():
        for taxon, genome in sorted(result["genomes"].items()):
            if taxon not in cfg.groups["wanted"] + cfg.groups["near"] + cfg.groups["far"]:
                continue
            cds_offset = 0
            for index, (start, end) in enumerate(genome.intervals):
                sequence = bytes(genome.seq[start:end]).decode("ascii")
                out.append(Exon(taxon, gene_name, index + 1, cds_offset, sequence))
                cds_offset += end - start
    return out
