"""Reference exhaustive scan: candidate list and near-hit table.

This is the "dumb loop" that reports facts: every candidate guide (deduplicated
from the target gene's sites) is compared with every site, keeping sites whose
PAM-proximal 12 nt are identical and whose distal part differs by at most
MAX_DISTAL.  Site enumeration itself lives in `Project13_generating.sites` (shared with the
generator, which needs it to plant similar copies).

中文说明：穷举扫描——候选列表 + 近邻命中表，只报事实、不判好坏。
位点枚举在 `Project13_generating.sites`（生成侧埋相似拷贝时也要用），本模块只做候选去重与命中比对。
"""

from __future__ import annotations

from collections import defaultdict

from Project13_generating.records import Exon
from Project13_generating.sites import (MAX_DISTAL, PAM_DISTAL, PAM_PROXIMAL, Site, enumerate_sites,
                       revcomp)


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
    """Seed-and-extend: bucket sites by their PAM-proximal 12-mer.

    Because the rule requires those 12 nt to be identical, the bucket is exact:
    only sites sharing the seed can be a hit.  This is the fast, lossless search
    that `bench` compares against the brute-force loop.

    中文说明：种子索引法——按"近端 12 nt"给所有位点分桶，再只在桶内比对。
    为什么这样是无损的：规则本身要求近端 12 nt 完全相同，所以不共享这 12 nt 的位点
    绝不可能是命中。分桶因此只是等价改写，不会漏掉任何命中——这一点由
    refscan/tests 与穷举法逐行对照来保证。
    """
    buckets: dict[str, list[Site]] = defaultdict(list)
    for site in sites:
        buckets[site.spacer[-PAM_PROXIMAL:]].append(site)
    rows: list[dict] = []
    for candidate in cands:
        for site in buckets.get(candidate[-PAM_PROXIMAL:], ()):  # type: ignore[arg-type]
            distance = distal_distance(candidate, site.spacer)
            if distance is None or distance > max_distal:
                continue
            rows.append(hit_row(candidate, site, distance))
    # 固定排序，保证同一份数据每次运行输出完全一致
    rows.sort(key=lambda r: (r["spacer"], r["taxon"], r["gene"], r["cds_coord"], r["strand"]))
    return rows
