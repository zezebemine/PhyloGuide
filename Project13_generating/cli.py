"""Command line for the generator: generate / sweep / import-real.

The reference scan, labelling and self check live in a separate package:

    python -m Project13_generating.refscan.cli scan|label|check --data <dataset>

中文说明：生成侧命令行，只保留 generate / sweep / import-real。
穷举扫描、标注、自检在独立包 `refscan` 里：
    python -m Project13_generating.refscan.cli scan|label|check --data <数据集>
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path

from . import __version__
from .config import BLOCK_PLANS, PRESETS, save_config, with_block_plan, with_conservation
from .evolve import evolve_all
from .io import read_table, write_fasta, write_table
from .real import import_real
from .records import exon_records
from .rules import DEFAULT_RULE
from .scenarios import apply_similar_copies, as_json as scenarios_json
from .tree import check_ultrametric, find_clade, leaf_names, to_newick

REF_FIELDS = ["reference_id", "species_id", "gene_id", "exon_rank", "cds_start",
              "sequence_length", "assembly_or_source", "coordinate_system"]
COORDINATE_SYSTEM = ("0-based half-open CDS interval; plus strand starts at cds_coord; "
                     "minus strand 20 nt starts three bases after cds_coord")


def build_dataset(cfg, out: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    evolved = evolve_all(cfg)
    root = evolved["root"]
    leaf_set = leaf_names(root)
    for group, taxa in cfg.groups.items():
        missing = [taxon for taxon in taxa if taxon not in leaf_set]
        if missing:
            raise SystemExit(f"group {group} names taxa that are not in the tree: {missing}")
    depth_table = check_ultrametric(root)
    for scope, taxa in cfg.scopes.items():
        missing = [taxon for taxon in taxa if taxon not in leaf_set]
        if missing:
            raise SystemExit(f"scope {scope} names taxa that are not in the tree: {missing}")
        if find_clade(root, taxa) is None:
            raise SystemExit(f"scope {scope} is not a clade of the tree")

    copies, skipped_copies = apply_similar_copies(evolved, cfg)
    exons = exon_records(evolved, cfg)

    posmap_problems = 0
    posmap_inserted = 0
    for result in evolved["genes"].values():
        for name, posmap in result["posmaps"].items():
            alive = [value for value in posmap if value >= 0]
            if alive != sorted(alive) or len(set(alive)) != len(alive):
                posmap_problems += 1
            elif alive and max(alive) >= result["lengths"][name]:
                posmap_problems += 1
            else:
                inserted = result["lengths"][name] - len(alive)
                posmap_inserted += inserted
                if inserted < 0:
                    posmap_problems += 1

    write_fasta(out / "sequences.fasta", exons)
    refs = []
    for exon in sorted(exons, key=lambda e: (e.gene, e.taxon, e.index)):
        refs.append({
            "reference_id": f"{exon.taxon}_{exon.gene}_e{exon.index}",
            "species_id": exon.taxon,
            "gene_id": exon.gene,
            "exon_rank": exon.index,
            "cds_start": exon.cds_start,
            "sequence_length": len(exon.sequence),
            "assembly_or_source": f"simulated seed {cfg.seed}",
            "coordinate_system": COORDINATE_SYSTEM,
        })
    write_table(out / "refs.tsv", REF_FIELDS, refs)
    (out / "tree.nwk").write_text(to_newick(root) + "\n", encoding="utf-8", newline="\n")
    groups = [(taxon, group) for group in ("wanted", "near", "far") for taxon in cfg.groups[group]]
    write_table(out / "groups.tsv", ["taxon", "group"], [{"taxon": t, "group": g} for t, g in groups])
    save_config(cfg, out / "config.json")
    (out / "rules.json").write_text(json.dumps(DEFAULT_RULE, indent=2) + "\n", encoding="utf-8", newline="\n")
    (out / "scenarios.json").write_text(json.dumps(scenarios_json(copies, skipped_copies), indent=2) + "\n",
                                        encoding="utf-8", newline="\n")
    stats = {gene: evolved["genes"][gene]["stats"] for gene in evolved["genes"]}
    # 树的规模只在 config.json 里留一份权威记录（depth 是派生量），
    # meta 只记"实测"的东西，避免同一个数字两处各写一遍、日后漂移
    meta = {
        "version": __version__,
        "tip_depths": depth_table,
        "gene_lengths": {gene: {t: evolved["genes"][gene]["lengths"][t] for t in evolved["genes"][gene]["lengths"]}
                         for gene in evolved["genes"]},
        "exons": {gene: {t: [list(s) for s in evolved["genes"][gene]["exons"][t]]
                         for t in evolved["genes"][gene]["exons"]}
                  for gene in evolved["genes"]},
        "blocks": {gene: {t: [list(s) for s in evolved["genes"][gene]["blocks"][t]]
                          for t in evolved["genes"][gene]["blocks"]}
                   for gene in evolved["genes"]},
        "stats": stats,
        "posmap_problems": posmap_problems,
        "posmap_inserted": posmap_inserted,
        "scenarios": [copy.id for copy in copies],
        "scenario_skips": skipped_copies,
        "ancestor_stops_repaired": {gene: evolved["genes"][gene]["ancestor_stops_repaired"]
                                    for gene in evolved["genes"]},
        # 参数只以 config.json 为准：meta 里只记"实测"结果，不重复任何参数，也不放指针字段
        "notes": {
            "tree": "hand-written, ultrametric; branch length = mutation budget",
            "labels": "none at generation time",
        },
    }
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8", newline="\n")
    return {"exons": len(exons), "taxa": sum(len(v) for v in cfg.groups.values())}


def cmd_generate(args: argparse.Namespace) -> int:
    factory = PRESETS[args.preset]
    cfg = factory(args.seed)
    if args.blocks and args.blocks != "design":
        cfg = with_block_plan(cfg, args.blocks)
    info = build_dataset(cfg, Path(args.out))
    print(f"generated {info['exons']} exon records, {len(cfg.genes)} genes, {info['taxa']} taxa -> {args.out}")
    return 0


def cmd_sweep(args: argparse.Namespace) -> int:
    import itertools
    import time
    from dataclasses import replace

    # sweep 需要把这些组合跑成完整数据集（含 sites/hits/truth），所以显式依赖参考扫描包；
    # generate 本身不依赖 refscan（保持"只生成"可以单独用）。
    from Project13_generating.refscan.cli import main as refscan_main

    from .tree import scale_lengths

    base = PRESETS[args.preset](args.seed)
    if args.grid:
        text = args.grid.strip()
        if text.startswith("{"):
            grid = json.loads(text)                 # inline JSON
        else:
            grid = json.loads(Path(text).read_text(encoding="utf-8"))
        if not isinstance(grid, dict):
            raise ValueError(f"--grid must be a JSON object, got {type(grid).__name__}")
        unknown = set(grid) - {"depth_factor", "gc", "copies", "conservation", "blocks"}
        if unknown:
            raise ValueError(f"--grid has unknown keys {sorted(unknown)}; "
                             "expected depth_factor / gc / copies / conservation / blocks")
        depth_factors = [float(v) for v in grid.get("depth_factor", [1.0])]
        gcs = [None if v is None else float(v) for v in grid.get("gc", [None])]
        copies = [None if v is None else int(v) for v in grid.get("copies", [None])]
        conservation = [float(v) for v in grid.get("conservation", [1.0])]
        block_plans = list(grid.get("blocks", [None]))
    else:
        depth_factors = [float(part) for part in args.factors.split(",") if part.strip()]
        gcs, copies, conservation, block_plans = [None], [None], [1.0], [None]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows: list[dict] = []
    for factor, gc, copy_count, conserv, plan in itertools.product(
            depth_factors, gcs, copies, conservation, block_plans):
        name = f"{args.preset}_d{factor:g}" + (f"_gc{gc:g}" if gc is not None else "") + (
            f"_c{copy_count}" if copy_count is not None else "") + (
            f"_k{conserv:g}" if conserv != 1.0 else "") + (f"_{plan}" if plan else "")
        directory = out / f"{name}_s{args.seed}"
        started = time.perf_counter()
        row = {
            "preset": args.preset,
            "seed": args.seed,
            "depth_factor": factor,
            "gc": base.gc if gc is None else gc,
            "copies": base.n_similar_copies if copy_count is None else copy_count,
            "conservation": conserv,
            "blocks": plan or "design",
            "candidates": 0,
            "positives_wanted": 0,
            "positives_wanted_near": 0,
            "positives_single": 0,
            "check_ok": 0,
            "seconds": 0.0,
            "error": "",
        }
        try:
            cfg = replace(
                base,
                newick=scale_lengths(base.newick, factor),
                per_generation=base.per_generation * factor,
                gc=base.gc if gc is None else gc,
                n_similar_copies=base.n_similar_copies if copy_count is None else copy_count,
            )
            # layout first, then scale the block sizes: the other order would throw
            # the conservation factor away when a non-default plan is requested
            # 中文说明：先落区块、再按 conservation factor 缩放；顺序反了，
            # 自定义 plan 时保守程度会被覆盖回 1.0。
            if plan and plan != "design":
                cfg = with_block_plan(cfg, plan)
            cfg = with_conservation(cfg, conserv)
            build_dataset(cfg, directory)
            refscan_main(["scan", "--data", str(directory)])
            refscan_main(["label", "--data", str(directory)])
            counts = {
                scope: sum(1 for row in read_table(directory / scope / "truth.tsv")
                           if row["positive_d0"] == "1")
                for scope in cfg.scopes
            }
            candidates = sum(1 for _ in open(directory / "candidates.tsv", encoding="utf-8")) - 1
            check_status = refscan_main(["check", "--data", str(directory)])
            row.update({
                "candidates": candidates,
                "positives_wanted": counts.get("wanted", 0),
                "positives_wanted_near": counts.get("wanted_near", 0),
                "positives_single": counts.get("single", 0),
                "check_ok": int(check_status == 0),
            })
            print(f"{name}: candidates={candidates} positives={counts} "
                  f"{time.perf_counter() - started:.1f}s")
        except (ValueError, OSError) as exc:
            # one impossible grid point must not throw away the whole sweep
            # 中文说明：单个不可能的组合不能把整轮扫描丢掉——写进 error 列，继续跑。
            shutil.rmtree(directory, ignore_errors=True)
            row["error"] = f"{type(exc).__name__}: {exc}"
            print(f"{name}: skipped ({row['error']})")
        row["seconds"] = round(time.perf_counter() - started, 3)
        rows.append(row)
        write_table(out / "summary.tsv", list(rows[0].keys()), rows)   # survive a crash
    if rows:
        write_table(out / "summary.tsv", list(rows[0].keys()), rows)
    return 0


def cmd_import_real(args: argparse.Namespace) -> int:
    info = import_real(Path(args.source), Path(args.out), args.target)
    print(f"imported {info['records']} exon records from {info['taxa']} taxa -> {args.out} "
          f"(scopes: {', '.join(info['scopes'])})")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="Project13_generating", description="Project 13 data generator")
    sub = parser.add_subparsers(dest="command", required=True)

    gen = sub.add_parser("generate", help="generate sequences and metadata")
    gen.add_argument("--out", required=True)
    gen.add_argument("--seed", type=int, default=13)
    gen.add_argument("--preset", choices=sorted(PRESETS), default="v0")
    gen.add_argument("--blocks", choices=sorted(BLOCK_PLANS), help="block layout plan (default: design)")
    gen.set_defaults(func=cmd_generate)

    sweep = sub.add_parser("sweep", help="generate a parameter sweep and summarise it")
    sweep.add_argument("--out", required=True)
    sweep.add_argument("--seed", type=int, default=13)
    sweep.add_argument("--preset", choices=sorted(PRESETS), default="v0")
    sweep.add_argument("--factors", default="0.5,1,2")
    sweep.add_argument("--grid", help="JSON grid: depth_factor / gc / copies lists")
    sweep.set_defaults(func=cmd_sweep)

    importer = sub.add_parser("import-real", help="import a real FASTA/tree dataset")
    importer.add_argument("--source", required=True)
    importer.add_argument("--out", required=True)
    importer.add_argument("--target", required=True, help="target gene name")
    importer.set_defaults(func=cmd_import_real)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
