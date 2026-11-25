"""Import a real multi-species dataset into the same layout as the simulator.

Expected source directory:

    sequences.fasta   # exon records, header: reference_id;taxon;gene;exon;cds_start
    tree.nwk          # rooted tree over the taxa
    groups.tsv        # taxon <tab> group  (wanted / near / far)
    scopes.json       # {"wanted": [...], "wanted_near": [...], "single": [...]} (optional)
    target.txt        # gene name (one line), optional if --target is given

The importer copies the sequences and tree, writes `refs.tsv`, `config.json`,
`meta.json` and `rules.json`, and leaves the truth table to be derived later
(`label`) or skipped entirely - a real dataset has no authoritative labels.

中文说明：把真实的多物种数据导入成与模拟数据**完全相同的文件布局**。

源目录应包含：

    sequences.fasta   每条记录一个外显子，头写成 `reference_id;taxon;gene;exon;cds_start`
    tree.nwk          覆盖这些物种的有根树
    groups.tsv        两列：物种 <制表符> 分组（wanted / near / far），表头可有可无
    scopes.json       {"wanted": [...], "wanted_near": [...], "single": [...]}（可选，缺省时按分组推）
    target.txt        目标基因名（一行；用 --target 指定时可以没有）

导入器会复制序列与树，写出 refs.tsv / config.json / meta.json / rules.json，
**不写任何真值**：真实数据没有权威标签，`label` 后来算出来的只是一张"参考表"。

注意：真实模式下不要求 scope 是树上的 clade（真实数据的"范围"只是物种集合），
所以 sim check 在 real 模式下只做结构、refs 与命中自洽检查。
"""

from __future__ import annotations

import json
from pathlib import Path

from .tree import compute_depths, leaf_names, parse_newick

# 坐标约定（写进 refs.tsv 的 coordinate_system 列，便于别人核对）
COORDINATE_SYSTEM = ("0-based half-open CDS interval; plus strand starts at cds_coord; "
                     "minus strand 20 nt starts three bases after cds_coord")


def _read_exons(path: Path) -> list[dict]:
    """只读 FASTA 头里的注释，统计每条记录属于哪个物种/基因/外显子、有多长。

    序列本身不需要解析内容（导入时整份复制），这里只要元信息。
    """
    exons = []
    header = None
    chunks: list[str] = []

    def flush() -> None:
        """把上一条记录的头部信息与本条序列长度收进列表。"""
        if header is None:
            return
        fields = dict(part.split("=", 1) for part in header.split(";"))
        exons.append({
            "taxon": fields["taxon"],
            "gene": fields["gene"],
            "exon": int(fields["exon"]),
            "cds_start": int(fields["cds_start"]),
            "length": len("".join(chunks)),
        })

    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            flush()
            header = line[1:].strip()
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    flush()
    return exons


def import_real(source: Path, destination: Path, target_gene: str) -> dict:
    """把 source 下的真实数据导入 destination，返回规模摘要。

    依次做：必需文件检查 → 读 FASTA 注释 → 读分组（表头可选、物种必须存在）
    → 读树并双向核对物种集合 → 读/推 scopes（物种必须存在）→ 检查目标基因存在
    → 复制文件、写 refs.tsv / config.json / meta.json / rules.json。
    任何一项不满足都直接报错，绝不生成一份"看起来能用"的半成品。
    """
    for required in ("sequences.fasta", "tree.nwk", "groups.tsv"):
        if not (source / required).exists():
            raise FileNotFoundError(f"{required} is missing from {source}")
    exons = _read_exons(source / "sequences.fasta")
    if not exons:
        raise ValueError("no FASTA records found")
    taxa = sorted({row["taxon"] for row in exons})
    taxa_set = set(taxa)
    genes = sorted({row["gene"] for row in exons})

    # ---- 读分组：表头可有可无，物种必须在 FASTA 里出现 ----
    groups: dict[str, list[str]] = {"wanted": [], "near": [], "far": []}
    for number, line in enumerate((source / "groups.tsv").read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            raise ValueError(f"groups.tsv line {number}: expected 2 columns, got {line!r}")
        taxon, group = parts[0].strip(), parts[1].strip()
        if number == 1 and taxon.lower() in {"taxon", "species", "species_id"}:
            continue                                    # 第一行是表头就跳过
        if taxon not in taxa_set:
            raise ValueError(f"groups.tsv line {number}: unknown taxon {taxon!r}")
        groups.setdefault(group, []).append(taxon)
    if not groups["wanted"]:
        raise ValueError("groups.tsv has no wanted taxa")

    # ---- 读树，并双向核对：树不能缺 FASTA 里的物种，也不能多出 FASTA 没有的物种 ----
    root = parse_newick((source / "tree.nwk").read_text(encoding="utf-8"))
    compute_depths(root)
    tree_taxa = leaf_names(root)
    missing = taxa_set - tree_taxa
    extra = tree_taxa - taxa_set
    if missing:
        raise ValueError(f"tree.nwk is missing taxa present in the FASTA: {sorted(missing)}")
    if extra:
        raise ValueError(f"tree.nwk has taxa absent from the FASTA: {sorted(extra)}")

    # ---- 读 scopes；没有给就按分组推一份默认范围 ----
    scopes_path = source / "scopes.json"
    if scopes_path.exists():
        scopes = json.loads(scopes_path.read_text(encoding="utf-8"))
        for name, members in scopes.items():
            unknown = sorted(set(members) - taxa_set)
            if unknown:
                raise ValueError(f"scopes.json scope {name!r} names unknown taxa: {unknown}")
    else:
        wanted = groups["wanted"]
        scopes = {
            "wanted": wanted,
            "wanted_near": wanted + groups["near"],
            "single": wanted[:1],
        }
    if target_gene not in genes:
        raise ValueError(f"target gene {target_gene!r} not found in the FASTA (genes: {genes})")

    # ---- 开始写文件：序列与树整份复制，保证字节不变 ----
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "sequences.fasta").write_bytes((source / "sequences.fasta").read_bytes())
    (destination / "tree.nwk").write_text((source / "tree.nwk").read_text(encoding="utf-8").strip() + "\n",
                                          encoding="utf-8", newline="\n")
    (destination / "groups.tsv").write_text((source / "groups.tsv").read_text(encoding="utf-8"),
                                            encoding="utf-8", newline="\n")

    # ---- refs.tsv：每条外显子一行，字段与模拟数据完全一致 ----
    refs = []
    for row in sorted(exons, key=lambda r: (r["gene"], r["taxon"], r["exon"])):
        refs.append({
            "reference_id": f"{row['taxon']}_{row['gene']}_e{row['exon']}",
            "species_id": row["taxon"],
            "gene_id": row["gene"],
            "exon_rank": row["exon"],
            "cds_start": row["cds_start"],
            "sequence_length": row["length"],
            "assembly_or_source": "real import",
            "coordinate_system": COORDINATE_SYSTEM,
        })
    with (destination / "refs.tsv").open("w", newline="", encoding="utf-8") as handle:
        handle.write("reference_id\tspecies_id\tgene_id\texon_rank\tcds_start\t"
                     "sequence_length\tassembly_or_source\tcoordinate_system\n")
        for row in refs:
            handle.write("\t".join(str(row[key]) for key in (
                "reference_id", "species_id", "gene_id", "exon_rank", "cds_start",
                "sequence_length", "assembly_or_source", "coordinate_system")) + "\n")

    # ---- config.json：mode 标成 real，生成参数留空（真实数据不是我们造的）----
    config = {
        "seed": 0,
        "mode": "real",
        "groups": groups,
        "newick": (source / "tree.nwk").read_text(encoding="utf-8").strip(),
        "target_gene": target_gene,
        "scopes": scopes,
        "genes": [],
        "gc": None,
        "intron_rate": None,
        "rho_indel": None,
        "min_exon_len": None,
        "depth": None,
    }
    (destination / "config.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8", newline="\n")

    # ---- meta.json：明确写下"没有真值"，避免后人把参考表当答案 ----
    meta = {
        "mode": "real",
        "source": str(source),
        "n_taxa": len(taxa),
        "n_records": len(exons),
        "target_gene": target_gene,
        "notes": {
            "truth": "not generated: a real dataset has no authoritative labels",
            "use": "run `scan` to index sites; `label` will derive a *reference* table if you ask for it",
        },
    }
    (destination / "meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8", newline="\n")

    # ---- rules.json：与模拟数据同一套默认规则，保证流程可直接复用 ----
    (destination / "rules.json").write_text(json.dumps({
        "rule": "mismatch", "proximal_prefix": 12, "d_levels": [0, 1, 2],
        "coverage": "all_scope_exact",
    }, indent=2) + "\n", encoding="utf-8", newline="\n")
    return {"taxa": len(taxa), "records": len(exons), "scopes": list(scopes)}
