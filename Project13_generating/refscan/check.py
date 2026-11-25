"""Self check for a generated dataset: structure, labels, regions, indels.

It only reads the dataset (no model objects), so it can run on any dataset that
follows the file contract; the checks themselves are the ones previously in
`refscan/check.py::cmd_check`.

中文说明：对生成的数据集做自检：树/代数、clade、读框与终止密码子、标签可复算、
区域方向、posmap、indel 密度、taxa/sites 口径等。只读文件，不依赖生成侧对象。
"""

from __future__ import annotations

import json
from pathlib import Path

from Project13_generating.io import read_fasta, read_table
from Project13_generating.tree import (check_same_generations, check_ultrametric, find_clade,
                      leaf_names, parse_newick)

from .label import TRUTH_FIELDS, label_scope
from .scan import MAX_DISTAL, PAM_PROXIMAL, Exon, candidates
from .stats import Z_BAR, two_proportion_z


def _check_real(data: Path, config_json: dict, meta: dict) -> int:
    """Structural checks for an imported real dataset (no model assumptions).

    中文说明：真实数据的结构自检：只查文件/引用/命中自洽，不套用模拟数据的模型假设
    （真实数据没有权威标签，也不要求 scope 是树上的 clade）。
    """
    problems: list[str] = []
    exons = read_fasta(data / "sequences.fasta")
    if not exons:
        problems.append("sequences.fasta has no records")
    taxa = {exon.taxon for exon in exons}
    groups = config_json.get("groups", {})
    declared = {t for group in groups.values() for t in group}
    if declared and not taxa <= declared:
        problems.append(f"FASTA taxa not declared in groups: {sorted(taxa - declared)}")
    if not declared <= taxa:
        problems.append(f"declared taxa missing from FASTA: {sorted(declared - taxa)}")
    refs = data / "refs.tsv"
    if refs.exists():
        by_id = {f"{e.taxon}_{e.gene}_e{e.index}": e for e in exons}
        for row in read_table(refs):
            exon = by_id.get(row["reference_id"])
            if exon is None:
                problems.append(f"refs row {row['reference_id']} has no FASTA record")
            elif int(row["sequence_length"]) != len(exon.sequence):
                problems.append(f"{row['reference_id']}: refs length mismatch")
    else:
        problems.append("refs.tsv is missing")
    sites = data / "sites.tsv"
    if sites.exists() and (data / "candidates.tsv").exists():
        candidates = {row["spacer"] for row in read_table(data / "candidates.tsv")}
        for hit in read_table(data / "hits.tsv"):
            if hit["spacer"] not in candidates:
                problems.append("hit for unknown candidate")
            if int(hit["spacer_end"]) != int(hit["spacer_start"]) + 20:
                problems.append("hit spacer interval is not 20 nt")
    if problems:
        for item in problems[:40]:
            print("ERROR:", item)
        print(f"check failed with {len(problems)} problem(s)")
        return 1
    print("OK (real): structure, refs and scan outputs are consistent")
    return 0


def cmd_check(args: argparse.Namespace) -> int:
    data = Path(args.data)
    problems: list[str] = []
    config_json = json.loads((data / "config.json").read_text(encoding="utf-8"))
    target_gene = config_json["target_gene"]

    # rules.json 是标签的唯一依据，必须与扫描口径、本版判定规则对得上
    rules_path = data / "rules.json"
    if not rules_path.exists():
        problems.append("rules.json is missing")
    else:
        rules = json.loads(rules_path.read_text(encoding="utf-8"))
        if rules.get("rule") != "mismatch":
            problems.append(f"rules.json rule={rules.get('rule')!r}, expected 'mismatch'")
        if rules.get("proximal_prefix") != PAM_PROXIMAL:
            problems.append(f"rules.json proximal_prefix={rules.get('proximal_prefix')!r}, "
                            f"but scan used {PAM_PROXIMAL}")
        levels = rules.get("d_levels", [])
        if not levels or max(int(v) for v in levels) > MAX_DISTAL:
            problems.append(f"rules.json d_levels={levels!r} asks for more than scan's d={MAX_DISTAL}")
        if rules.get("coverage") != "all_scope_exact":
            problems.append(f"rules.json coverage={rules.get('coverage')!r}, expected 'all_scope_exact'")
    all_taxa = tuple(t for group in ("wanted", "near", "far") for t in config_json["groups"][group])

    meta = json.loads((data / "meta.json").read_text(encoding="utf-8"))
    real_mode = meta.get("mode") == "real"
    if real_mode:
        return _check_real(data, config_json, meta)

    root = parse_newick((data / "tree.nwk").read_text(encoding="utf-8"))
    tip_depths: list[tuple[str, float]] = []
    try:
        tip_depths = check_ultrametric(root)
    except ValueError as exc:
        problems.append(str(exc))
    # "contemporary species" is defined structurally: every tip must be the same
    # number of generations below the root, not merely the same total branch length
    # 中文说明："现存物种同代"按结构定义：每个末端到根的分代数相同，
    # 而不只是总枝长相同（枝长和相等不能当作同代的判据）。
    try:
        heights = check_same_generations(root)
        generations = sorted(set(heights.values()))
        if len(generations) == 1:
            print(f"tree: {len(heights)} tips, {generations[0]} generations each")
        expected = config_json.get("generations")
        missing = [key for key in ("generations", "per_generation", "depth")
                   if config_json.get(key) is None]
        if missing:
            problems.append(f"config.json is missing {missing}; generations / depth cannot be checked")
        if expected is not None and generations[0] != expected:
            problems.append(f"tree has {generations[0]} generations but config.json says {expected}")
        per_generation = config_json.get("per_generation")
        depth = config_json.get("depth")
        if per_generation is not None and depth is not None:
            implied = generations[0] * per_generation
            if abs(implied - depth) > 1e-9:
                problems.append(
                    f"config.json depth {depth} != generations {generations[0]} × "
                    f"per_generation {per_generation} = {implied}")
            if tip_depths and abs(tip_depths[0][1] - depth) > 1e-9:
                problems.append(
                    f"measured tip depth {tip_depths[0][1]} != config.json depth {depth}")
    except ValueError as exc:
        problems.append(str(exc))
    for scope, taxa in config_json["scopes"].items():
        if find_clade(root, tuple(taxa)) is None:
            problems.append(f"scope {scope} is not a clade")

    exons = read_fasta(data / "sequences.fasta")
    seen_taxa = {exon.taxon for exon in exons}
    if seen_taxa != set(all_taxa):
        problems.append(f"FASTA taxa {sorted(seen_taxa)} != species {sorted(all_taxa)}")

    # refs.tsv must describe exactly the FASTA records
    # 中文说明：refs.tsv 必须与 FASTA 记录逐条对应（不多、不少、字段一致）。
    refs_path = data / "refs.tsv"
    if not refs_path.exists():
        problems.append("refs.tsv is missing")
    else:
        by_id = {f"{e.taxon}_{e.gene}_e{e.index}": e for e in exons}
        seen = set()
        for row in read_table(refs_path):
            identifier = row["reference_id"]
            if identifier in seen:
                problems.append(f"duplicate reference {identifier}")
            seen.add(identifier)
            exon = by_id.get(identifier)
            if exon is None:
                problems.append(f"refs row {identifier} has no FASTA record")
                continue
            if int(row["sequence_length"]) != len(exon.sequence):
                problems.append(f"{identifier}: refs length {row['sequence_length']} != FASTA {len(exon.sequence)}")
            if int(row["cds_start"]) != exon.cds_start:
                problems.append(f"{identifier}: refs cds_start mismatch")
        if seen != set(by_id):
            problems.append("refs.tsv does not cover every FASTA record exactly once")

    by_gene: dict[tuple[str, str], list[Exon]] = {}
    for exon in exons:
        by_gene.setdefault((exon.taxon, exon.gene), []).append(exon)
    for (taxon, gene), records in by_gene.items():
        records.sort(key=lambda e: e.index)
        cds = "".join(record.sequence for record in records)
        if len(cds) % 3:
            problems.append(f"{taxon}/{gene}: CDS length {len(cds)} is not a multiple of 3")
        for start in range(0, len(cds) - 2, 3):
            if cds[start:start + 3] in {"TAA", "TAG", "TGA"}:
                problems.append(f"{taxon}/{gene}: internal stop codon at codon {start // 3}")
                break

    # scenarios: the payload must be where it says it is, and it must bite
    # 中文说明：受控情形：payload 必须真的在它声称的位置，而且必须真的影响判定。
    scenario_path = data / "scenarios.json"
    if scenario_path.exists():
        scenarios = json.loads(scenario_path.read_text(encoding="utf-8")).get("items", [])
        for item in scenarios:
            for taxon, where in item.get("placed", {}).items():
                records = by_gene.get((taxon, where["gene"]), [])
                if not records:
                    problems.append(f"{item['id']}: missing gene {where['gene']} in {taxon}")
                    continue
                cds = "".join(record.sequence for record in sorted(records, key=lambda e: e.index))
                start = where["cds_start"]
                if cds[start:start + 23] != item["payload"]:
                    problems.append(f"{item['id']}: payload not found at {taxon}/{where['gene']}:{start}")
        if scenarios:
            other_gene_evidence = any(int(row.get("n_other_gene_d0", 0)) > 0 for row in
                                      read_table(data / "wanted" / "truth.tsv"))
            if not other_gene_evidence:
                problems.append("scenarios placed but no other-gene hit appears in truth")

    rule = json.loads((data / "rules.json").read_text(encoding="utf-8"))
    cands = [row["spacer"] for row in read_table(data / "candidates.tsv")]
    raw_hits = read_table(data / "hits.tsv")
    cand_set = set(cands)
    site_index = {
        (row["taxon"], row["gene"], row["exon"], row["strand"], int(row["cds_coord"])): row["spacer"]
        for row in read_table(data / "sites.tsv")
    }
    for hit in raw_hits:
        hit["distal_mismatches"] = int(hit["distal_mismatches"])
        hit["cds_coord"] = int(hit["cds_coord"])
        hit["spacer_start"] = int(hit["spacer_start"])
        hit["spacer_end"] = int(hit["spacer_end"])
        if hit["spacer"] not in cand_set:
            problems.append(f"hit for unknown candidate {hit['spacer'][:10]}")
        if int(hit["distal_mismatches"]) > 2:
            problems.append("hit distal distance above 2")
        if hit["spacer_end"] != hit["spacer_start"] + 20:
            problems.append("hit spacer interval is not 20 nt")
        site_spacer = site_index.get((hit["taxon"], hit["gene"], hit["exon"], hit["strand"], hit["cds_coord"]))
        if site_spacer is None:
            problems.append("hit does not match any scanned site")
        elif site_spacer[-12:] != hit["spacer"][-12:]:
            problems.append("near hit without identical PAM-proximal 12 nt")
    for scope_name, scope in config_json["scopes"].items():
        stored = read_table(data / scope_name / "truth.tsv")
        fresh = label_scope(cands, raw_hits, tuple(scope), target_gene, rule)
        if len(stored) != len(fresh):
            problems.append(f"[{scope_name}] truth row count {len(stored)} != {len(fresh)}")
            continue
        for old, new in zip(stored, fresh):
            for field in TRUTH_FIELDS:
                if str(old.get(field, "")) != str(new.get(field, "")):
                    problems.append(f"[{scope_name}] {old['spacer'][:10]} field {field}: {old.get(field)} != {new.get(field)}")
                    break

    # region class -> label: the three block classes must behave as designed
    # 中文说明：区域类别 → 标签：三类区块必须表现出设计的行为（这是统计证据，不是完整性检查）。
    meta = json.loads((data / "meta.json").read_text(encoding="utf-8"))
    exons_meta = meta.get("exons", {}).get(target_gene, {})
    blocks_meta = meta.get("blocks", {}).get(target_gene, {})
    model_blocks = sorted(
        (block["kind"], block["clade"])
        for gene in config_json["genes"] if gene["name"] == target_gene
        for block in gene["blocks"]
    )
    for taxon, spans in blocks_meta.items():
        seen = sorted((span[2], span[3]) for span in spans)
        if seen != model_blocks:
            problems.append(f"{taxon}: block classes {seen} != gene model {model_blocks}")

    def block_of(taxon: str, cds_pos: int):
        exons = exons_meta.get(taxon)
        blocks = blocks_meta.get(taxon)
        if not exons or not blocks:
            return None
        acc = 0
        for start, end in exons:
            length = end - start
            if cds_pos < acc + length:
                gene_pos = start + (cds_pos - acc)
                for block in blocks:
                    if block[0] <= gene_pos < block[1]:
                        return block
                return None
            acc += length
        return None

    def region_key(block) -> str:
        kind, clade = block[2], block[3]
        return kind if clade == "wanted" else f"{kind}@{clade}"

    import collections as _collections

    # region stats are computed per scope: a block conserved in wanted_near is
    # only meaningful for the wanted_near scope.
    # 中文说明：区域统计按 scope 分开算；在 wanted_near 里保守的区块，只对 wanted_near 这个 scope 有意义。
    region_stats: dict[tuple[str, str], dict[str, int]] = _collections.defaultdict(
        lambda: {"n": 0, "positive": 0, "out_of_scope": 0, "partial": 0}
    )
    for scope_name in config_json["scopes"]:
        for row in read_table(data / scope_name / "truth.tsv"):
            if int(row["n_scope_exact"]) == 0:
                continue
            block = block_of(row["representative_taxon"], int(row["cds_coord"]))
            key = "neutral" if block is None else region_key(block)
            entry = region_stats[(scope_name, key)]
            entry["n"] += 1
            entry["positive"] += int(row["positive_d0"])
            entry["out_of_scope"] += int(int(row["n_out_scope_taxa_d0"]) > 0)
            entry["partial"] += int(float(row["recall"]) < 1.0)

    def stat(scope_name: str, key: str) -> dict[str, int]:
        return region_stats.get((scope_name, key), {"n": 0, "positive": 0, "out_of_scope": 0, "partial": 0})

    def rate(scope_name: str, key: str, field: str) -> float:
        entry = stat(scope_name, key)
        return entry[field] / entry["n"] if entry["n"] else float("nan")

    for scope_name in config_json["scopes"]:
        keys = sorted({key for (scope, key) in region_stats if scope == scope_name})
        for key in keys:
            entry = stat(scope_name, key)
            print(f"[{scope_name:11s}] region {key:26s} n={entry['n']:4d} "
                  f"positive={rate(scope_name, key, 'positive'):.2f} "
                  f"out_of_scope={rate(scope_name, key, 'out_of_scope'):.2f} "
                  f"partial={rate(scope_name, key, 'partial'):.2f}")

    # ordering assertions with a one-sided two-proportion z test, evaluated in the
    # scope the block belongs to.  A self check should only *assert* a direction
    # when the sample is big enough to see it; otherwise it reports and skips.
    # 中文说明：方向断言用单侧两比例 z 检验，并且只在区块所属的 scope 里评估；
    # 样本足够大才断言方向，否则只报告或跳过（skiptest）。
    from .stats import Z_BAR, two_proportion_z

    block_scopes: dict[str, str] = {}
    for block in blocks_meta.get(all_taxa[0], []):
        clade = block[3]
        scope_name = clade if clade in config_json["scopes"] else "wanted"
        block_scopes[region_key(block)] = scope_name
    MIN_N = 20          # below this the rates are too noisy to assert on
    for key, scope_name in sorted(block_scopes.items()):
        base = stat(scope_name, "neutral")
        entry = stat(scope_name, key)
        if entry["n"] < MIN_N or base["n"] < MIN_N:
            print(f"skiptest {key} ({scope_name}): n={entry['n']}, neutral n={base['n']} - too few rows to assert")
            continue
        if key.startswith("clade_conserved"):
            z = two_proportion_z(entry["positive"], entry["n"], base["positive"], base["n"])
            print(f"  z({key} positives > neutral) = {z:+.2f}")
            if z < Z_BAR:
                problems.append(
                    f"{key} does not yield more positives than neutral ({scope_name}); z={z:+.2f}")
        if key.startswith("shared_outside"):
            z = two_proportion_z(entry["out_of_scope"], entry["n"], base["out_of_scope"], base["n"])
            print(f"  z({key} out_of_scope > neutral) = {z:+.2f}")
            if z < Z_BAR:
                problems.append(
                    f"{key} does not yield more out-of-scope hits than neutral ({scope_name}); z={z:+.2f}")
        if key.startswith("taxon_specific"):
            own = rate(scope_name, key, "partial")
            conserved = rate(scope_name, "clade_conserved", "partial")
            if not (own >= 0.5 and own > conserved):
                problems.append(
                    f"{key} partial rate {own:.2f} is not clearly above clade_conserved ({conserved:.2f}) ({scope_name})"
                )

    # posmap sanity, recorded at generation time
    # 中文说明：posmap 健全性（生成时记录的坐标映射问题数）。
    if meta.get("posmap_problems"):
        problems.append(f"posmap validation reported {meta['posmap_problems']} problems")

    # indel density per block class must be lower in conserved blocks
    # 中文说明：indel 密度：保守区块必须低于中性区（纯化选择的近似）。
    block_bp: dict[str, int] = {}
    total_bp = 0
    for gene in config_json["genes"]:
        total_bp += gene["length"]
        if gene["name"] != target_gene:
            continue
        for block in gene["blocks"]:
            block_bp[block["kind"]] = block_bp.get(block["kind"], 0) + block["end"] - block["start"]
    neutral_bp = total_bp - sum(block_bp.values())
    indel_counts: dict[str, int] = {}
    for gene_name, gene_stats in meta.get("stats", {}).items():
        indels = gene_stats.get("indels", {})
        if "by_block" not in indels:
            problems.append(f"{gene_name}: meta.stats.indels has no by_block counts; "
                            "regenerate the dataset (older output lacks the field)")
            continue
        for kind, value in indels["by_block"].items():
            indel_counts[kind] = indel_counts.get(kind, 0) + value

    def density(kind: str, bp: int) -> float:
        return indel_counts.get(kind, 0) / bp if bp else 0.0

    conserved_density = density("clade_conserved", block_bp.get("clade_conserved", 0))
    neutral_density = density("neutral", neutral_bp)
    print(f"indel density: clade_conserved={conserved_density:.5f} neutral={neutral_density:.5f}")
    if conserved_density > 2 * neutral_density and indel_counts.get("clade_conserved", 0) >= 2:
        problems.append("indel density in clade_conserved is more than twice the neutral density")
    # indels are rejected inside conserved blocks on purpose (see evolve._touches_conserved):
    # one 3 bp event would shift every downstream 20-mer and silence the block
    # 中文说明：保守区块内故意拒绝 indel（见 evolve._touches_conserved）；
    # 一次 3 bp 事件就会让下游所有 20-mer 错位，区块立刻失去判别力。
    for kind in ("clade_conserved", "shared_outside"):
        if indel_counts.get(kind, 0):
            problems.append(f"{indel_counts[kind]} indel(s) landed inside a {kind} block; "
                            "conserved blocks must stay indel-free")

    # the two out-of-scope counts must be consistent
    # 中文说明：taxa 与 sites 两套 scope 外计数必须互相自洽（taxa ≤ sites 且都为零才判正样本）。
    for scope_name in config_json["scopes"]:
        for row in read_table(data / scope_name / "truth.tsv"):
            for level in ("0", "1", "2"):
                if int(row[f"n_out_scope_sites_d{level}"]) < int(row[f"n_out_scope_taxa_d{level}"]):
                    problems.append(f"[{scope_name}] sites < taxa at d={level} for {row['spacer'][:10]}")
                    break

    if problems:
        for item in problems[:40]:
            print("ERROR:", item)
        print(f"check failed with {len(problems)} problem(s)")
        return 1
    print("OK: ultrametric tree, clades, frame, no internal stops, truth is reproducible")
    return 0
