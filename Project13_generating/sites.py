
from __future__ import annotations

from dataclasses import dataclass

from .records import Exon

COMPLEMENT = str.maketrans("ACGT", "TGCA")

PAM_DISTAL = 8
PAM_PROXIMAL = 12
MAX_DISTAL = 2


def revcomp(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Site:

    spacer: str
    pam: str
    strand: str
    taxon: str
    gene: str
    exon: int
    chrom_start: int
    cds_coord: int
    spacer_start: int
    spacer_end: int


def enumerate_sites(exons: list[Exon]) -> list[Site]:
    sites: list[Site] = []
    for exon in exons:
        seq = exon.sequence
        last = len(seq) - 22
        for i in range(max(last, 0)):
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
