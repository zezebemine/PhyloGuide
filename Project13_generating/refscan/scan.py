"""Exhaustive reference scan under the generator's established truth rules."""

from __future__ import annotations

from Project13_generating.records import Exon
from Project13_generating.sites import (MAX_DISTAL, PAM_DISTAL, PAM_PROXIMAL, Site, enumerate_sites,
                       revcomp)

from .exhaustive import exhaustive_alignments


def candidates(sites: list[Site], target_gene: str) -> list[str]:
    return sorted({site.spacer for site in sites if site.gene == target_gene})


def distal_distance(candidate: str, other: str) -> int | None:
    if candidate[-PAM_PROXIMAL:] != other[-PAM_PROXIMAL:]:
        return None
    return sum(left != right for left, right in zip(candidate[:PAM_DISTAL], other[:PAM_DISTAL]))


def hit_row(candidate: str, site: "Site", distance: int) -> dict:
    positions = [i for i, (a, b) in enumerate(zip(candidate[:PAM_DISTAL], site.spacer[:PAM_DISTAL]))
                 if a != b]
    return {
        "spacer": candidate,
        "taxon": site.taxon,
        "gene": site.gene,
        "exon": site.exon,
        "strand": site.strand,
        "pam": site.pam,
        "cds_coord": site.cds_coord,
        "spacer_start": site.spacer_start,
        "spacer_end": site.spacer_end,
        "distal_mismatches": distance,
        "mismatch_positions": ",".join(str(p) for p in positions),
        "mismatch_changes": ",".join(f"{p}:{candidate[p]}>{site.spacer[p]}" for p in positions),
    }


def near_hits(cands: list[str], sites: list[Site], max_distal: int = MAX_DISTAL) -> list[dict]:
    """Check every candidate/site pair under the existing gap-free reference rule."""
    rows = []
    for candidate in cands:
        for site in sites:
            if candidate[-PAM_PROXIMAL:] != site.spacer[-PAM_PROXIMAL:]:
                continue
            for alignment in exhaustive_alignments(
                candidate, site.spacer, max_edit_distance=max_distal, max_total_bulge_nt=0
            ):
                rows.append(hit_row(candidate, site, alignment["mismatch_count"]))
    rows.sort(key=lambda r: (r["spacer"], r["taxon"], r["gene"], r["cds_coord"], r["strand"]))
    return rows
