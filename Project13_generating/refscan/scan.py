"""Exhaustive reference scan under the generator's established truth rules."""

from __future__ import annotations

from Project13_generating.records import Exon
from Project13_generating.sites import (MAX_DISTAL, PAM_DISTAL, PAM_PROXIMAL, Site, enumerate_sites,
                       revcomp)

from .exhaustive import exhaustive_alignments


def candidates(sites: list[Site], target_gene: str) -> list[str]:
    """目标基因里出现过的所有 spacer，去重并排序。

    注意"位点"和"候选"不是一回事：1626 个位点可能只对应 430 个不同序列，
    因为亲缘近的物种在同一处往往是完全相同的 20-mer。
    """
    return sorted({site.spacer for site in sites if site.gene == target_gene})


def distal_distance(candidate: str, other: str) -> int | None:
    """Distal Hamming distance when the PAM-proximal part is identical.

    The PAM sits right of the spacer (3' end).  The last PAM_PROXIMAL
    nucleotides must match exactly; mismatches are only counted in the first
    PAM_DISTAL nucleotides (5' end).

    中文说明：若近端 12 nt 完全相同，返回远端的错配数；否则返回 None（根本不算命中）。
    PAM 在 spacer 右侧（3' 端），所以最后 12 nt（candidate[-12:]）必须一模一样，
    错配只在最前面 8 nt（candidate[:8]）里统计。
    """
    if candidate[-PAM_PROXIMAL:] != other[-PAM_PROXIMAL:]:
        return None
    return sum(left != right for left, right in zip(candidate[:PAM_DISTAL], other[:PAM_DISTAL]))


def hit_row(candidate: str, site: "Site", distance: int) -> dict:
    """One `hits.tsv` row: the exhaustive scan's own record, not an algorithm's result.

    中文说明：拼出 hits.tsv 的一行。这是穷举扫描自己的记录；评分/检索侧应当读这份文件，
    而不是 import 本函数（否则"用穷举验证索引"就变成自己验自己）。
    """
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
        # 便于人工核对：错配出现在哪几个位置、由什么变成什么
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
