"""Turn scanned facts into labels. This is the only module allowed to do so.

The rule is written down in rules.json and can be recomputed by anyone:

  coverage  = #scope taxa with an *exact* 20-mer in the target gene / |scope|
  off-target = a site whose PAM-proximal 12 nt are identical and whose distal
               part differs by at most d nucleotides (d = 0, 1, 2)
  positive  = coverage == 1 and no off-target at d = 0 outside the scope and
              no off-target at d = 0 in any other gene

CFD is deliberately not produced here: the evaluation side computes it from the
sequences with its own externally supplied matrix.

中文说明：把扫描出来的事实换算成标签——全项目只有这一个模块允许这么做。

判定规则同时写进 rules.json，任何人都能复算：

  覆盖度   = scope 内"在目标基因里精确命中"的物种数 / scope 物种总数
  脱靶位点 = 近端 12 nt 完全相同、远端最多差 d 个碱基的位点（d = 0/1/2 各一档）
  正样本   = 覆盖度等于 1
             且 d=0 档下"scope 外的物种"没有精确命中
             且 d=0 档下"其他基因"没有精确命中

CFD 不在这里产生：由评分环节从序列自行计算（惩罚矩阵由他们提供）。
"""

from __future__ import annotations

from Project13_generating.rules import DEFAULT_RULE

from .scan import MAX_DISTAL, PAM_PROXIMAL

# truth.tsv 的列顺序（写文件时按这个顺序输出）
TRUTH_FIELDS = [
    "spacer", "pam", "strand", "gene", "exon", "representative_taxon",
    "cds_coord", "spacer_start", "spacer_end",
    "n_scope", "n_scope_exact", "recall",
    "n_out_scope_taxa_d0", "n_out_scope_taxa_d1", "n_out_scope_taxa_d2",
    "n_out_scope_sites_d0", "n_out_scope_sites_d1", "n_out_scope_sites_d2",
    "n_other_gene_d0", "n_other_gene_d1", "n_other_gene_d2",
    "positive_d0", "positive_d1", "positive_d2",
]

# 默认规则；与 rules.json 的内容一致


def label_scope(cands: list[str], hits: list[dict], scope: tuple[str, ...],
                target_gene: str, rule: dict = DEFAULT_RULE) -> list[dict]:
    """Turn hits into one truth row per candidate.

    `hits` must carry integer `distal_mismatches` / `cds_coord` (the API converts the
    TSV text once); anything else is a caller bug and is rejected here rather than
    silently producing empty coverage.  No CFD columns are produced: CFD scoring
    belongs to the evaluation side, which computes it from the sequences.

    中文说明：对给定 scope，把命中表换算成"每个候选一行"的 truth 表。

    参数
    ----
    cands       : 候选 spacer 列表（扫描得到、去重后的序列）
    hits        : hits.tsv 的行；其中 distal_mismatches / cds_coord 必须是整数
                  （接口层已经转过一次；这里传字符串就报错，避免"静默算出空覆盖度"）
    scope       : 本次点名的物种集合（例如 wanted 的两个物种）
    target_gene : 目标基因名；只有它的命中才算"在正位置"
    rule        : 判定规则（来自 rules.json）

    说明
    ----
    不输出 cfd 列：CFD 打分属于评分环节，生成器不代劳。
    """
    for hit in hits:
        if not isinstance(hit["distal_mismatches"], int):
            raise TypeError(
                "label_scope expects integer distal_mismatches; convert the TSV columns first "
                "(see refscan.api.label_dataset)")

    scope_set = set(scope)

    # 规则自洽性检查：hits.tsv 是按 12 nt 近端建的，规则改成别的长度就无法复算
    prefix = rule.get("proximal_prefix", PAM_PROXIMAL)
    if prefix != PAM_PROXIMAL:
        raise ValueError(
            f"rules.json asks for a {prefix} nt PAM-proximal match but hits.tsv was built "
            f"with {PAM_PROXIMAL} nt; re-run `scan` with a matching rule instead of relabelling"
        )

    # 规则要的 d 档不能超过扫描时收录的上限，否则是"要求了没扫过的数据"
    levels = rule.get("d_levels", [0, 1, 2])
    if max(levels) > MAX_DISTAL:
        raise ValueError(
            f"rules.json asks for d={max(levels)} but hits.tsv only contains mismatches up to "
            f"d={MAX_DISTAL}; re-run `scan` with a larger max_distal instead of relabelling"
        )

    # 先按候选分组，避免每个候选都去遍历整张命中表
    by_candidate: dict[str, list[dict]] = {}
    for hit in hits:
        by_candidate.setdefault(hit["spacer"], []).append(hit)

    rows: list[dict] = []
    for candidate in cands:
        related = by_candidate.get(candidate, [])

        # 覆盖度：scope 内有多少物种在目标基因里"精确命中"（d=0）
        exact_taxa = {
            hit["taxon"] for hit in related
            if hit["distal_mismatches"] == 0
            and hit["gene"] == target_gene
            and hit["taxon"] in scope_set
        }
        n_scope = len(scope_set)
        coverage = len(exact_taxa) / n_scope if n_scope else 0.0

        # 每一档 d 分别统计三类脱靶：scope 外物种数、scope 外位点数、涉及的其他基因数
        counts = {}
        for level in levels:
            outside_taxa = {
                hit["taxon"] for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] == target_gene
                and hit["taxon"] not in scope_set
            }
            outside_sites = sum(
                1 for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] == target_gene
                and hit["taxon"] not in scope_set
            )
            other_genes = {
                hit["gene"] for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] != target_gene
            }
            counts[level] = (len(outside_taxa), outside_sites, len(other_genes))

        # 正样本：覆盖率满 + scope 外零精确命中 + 其他基因零精确命中
        positive = {
            level: int(coverage == 1.0 and counts[level][0] == 0 and counts[level][2] == 0)
            for level in levels
        }

        # 选一个"代表物种"来出坐标：优先 scope 内精确命中的、其次目标基因的、最后任意命中。
        # 原因是出现插入删除后各物种坐标不同，坐标只在该物种内部有效。
        representative = (
            [h for h in related if h["gene"] == target_gene and h["taxon"] in scope_set and h["distal_mismatches"] == 0]
            or [h for h in related if h["gene"] == target_gene]
            or related
        )
        if not representative:
            continue
        chosen = min(representative, key=lambda h: (h["cds_coord"], h["taxon"], h["strand"]))

        rows.append({
            "spacer": candidate,
            "pam": chosen["pam"],
            "strand": chosen["strand"],
            "gene": chosen["gene"],
            "exon": chosen["exon"],
            "representative_taxon": chosen["taxon"],
            "cds_coord": chosen["cds_coord"],
            "spacer_start": chosen["spacer_start"],
            "spacer_end": chosen["spacer_end"],
            "n_scope": n_scope,
            "n_scope_exact": len(exact_taxa),
            "recall": f"{coverage:.6f}",
            "n_out_scope_taxa_d0": counts[0][0] if 0 in counts else 0,
            "n_out_scope_taxa_d1": counts[1][0] if 1 in counts else 0,
            "n_out_scope_taxa_d2": counts[2][0] if 2 in counts else 0,
            "n_out_scope_sites_d0": counts[0][1] if 0 in counts else 0,
            "n_out_scope_sites_d1": counts[1][1] if 1 in counts else 0,
            "n_out_scope_sites_d2": counts[2][1] if 2 in counts else 0,
            "n_other_gene_d0": counts[0][2] if 0 in counts else 0,
            "n_other_gene_d1": counts[1][2] if 1 in counts else 0,
            "n_other_gene_d2": counts[2][2] if 2 in counts else 0,
            "positive_d0": positive.get(0, 0),
            "positive_d1": positive.get(1, 0),
            "positive_d2": positive.get(2, 0),
        })

    # 固定排序，保证每次输出一致（方便 diff 与字节级校验）
    rows.sort(key=lambda row: row["spacer"])
    return rows


def target_definition(scope: tuple[str, ...], all_taxa: tuple[str, ...], target_gene: str) -> dict:
    """写一份"这次要打谁"的说明文件，便于事后核对 scope 的含义。"""
    chosen = set(scope)
    return {
        "target_gene": target_gene,
        "wanted_species": list(scope),
        "unwanted_species": [taxon for taxon in all_taxa if taxon not in chosen],
    }
