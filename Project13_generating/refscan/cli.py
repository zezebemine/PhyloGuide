"""Command line for the reference exhaustive scan + truth labelling.

    python -m Project13_generating.refscan.cli scan  --data out/v0
    python -m Project13_generating.refscan.cli label --data out/v0
    python -m Project13_generating.refscan.cli check --data out/v0

中文说明：穷举扫描 + 标注 + 自检的命令行（与生成侧 `Project13_generating.cli` 分开）。
生成命令见 `python -m Project13_generating.cli generate ...`；评分/排序不在这里。
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

from Project13_generating.io import read_fasta, read_table, write_table

from .check import cmd_check
from .label import DEFAULT_RULE, TRUTH_FIELDS, label_scope, target_definition
from .scan import candidates, enumerate_sites, near_hits

SITE_FIELDS = ["spacer", "pam", "strand", "taxon", "gene", "exon",
               "chrom_start", "cds_coord", "spacer_start", "spacer_end"]
HIT_FIELDS = ["spacer", "taxon", "gene", "exon", "strand", "pam", "cds_coord",
              "spacer_start", "spacer_end", "distal_mismatches",
              "mismatch_positions", "mismatch_changes"]


def cmd_scan(args: argparse.Namespace) -> int:
    data = Path(args.data)
    config_json = json.loads((data / "config.json").read_text(encoding="utf-8"))
    target_gene = config_json["target_gene"]
    exons = read_fasta(data / "sequences.fasta")
    sites = enumerate_sites(exons)
    cands = candidates(sites, target_gene)
    hits = near_hits(cands, sites)
    write_table(data / "sites.tsv", SITE_FIELDS, [site.__dict__ for site in sites])
    write_table(data / "candidates.tsv", ["spacer"], [{"spacer": c} for c in cands])
    write_table(data / "hits.tsv", HIT_FIELDS, hits)
    print(f"scanned {len(sites)} sites, {len(cands)} candidates, {len(hits)} near hits")
    return 0


def cmd_label(args: argparse.Namespace) -> int:
    """Derive truth.tsv per scope from hits.tsv + rules.json (never from scenarios).

    中文说明：按 scope 从 hits.tsv + rules.json 推出 truth.tsv（绝不从 scenarios 推）。
    生成器只摆局面；判定只看命中和明文规则，所以任何人都能复算。
    """
    data = Path(args.data)
    config_json = json.loads((data / "config.json").read_text(encoding="utf-8"))
    target_gene = config_json["target_gene"]
    if config_json.get("mode") == "real":
        print("note: real dataset - truth.tsv here is a *reference* table derived from "
              "hits.tsv + rules.json, not ground truth")
    for entry in sorted(data.iterdir()):
        if (entry.is_dir() and entry.name not in config_json["scopes"]
                and (entry / "scope.txt").exists()):
            shutil.rmtree(entry)
            print(f"removed stale scope directory {entry.name}")
    all_taxa = tuple(t for group in ("wanted", "near", "far") for t in config_json["groups"][group])
    rule = json.loads((data / "rules.json").read_text(encoding="utf-8"))
    cands = [row["spacer"] for row in read_table(data / "candidates.tsv")]
    hits = read_table(data / "hits.tsv")
    for hit in hits:
        hit["distal_mismatches"] = int(hit["distal_mismatches"])
        hit["cds_coord"] = int(hit["cds_coord"])
        hit["spacer_start"] = int(hit["spacer_start"])
        hit["spacer_end"] = int(hit["spacer_end"])
    for scope_name, scope in config_json["scopes"].items():
        directory = data / scope_name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "scope.txt").write_text("".join(f"{t}\n" for t in scope), encoding="utf-8", newline="\n")
        definition = target_definition(tuple(scope), all_taxa, target_gene)
        (directory / "target_definition.json").write_text(
            json.dumps(definition, indent=2) + "\n", encoding="utf-8", newline="\n")
        rows = label_scope(cands, hits, tuple(scope), target_gene, rule)
        write_table(directory / "truth.tsv", TRUTH_FIELDS, rows)
        positives = sum(int(row["positive_d0"]) for row in rows)
        print(f"[{scope_name}] {len(rows)} candidates, positives_d0={positives}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="Project13_generating.refscan",
                                     description="reference exhaustive scan + truth labels")
    sub = parser.add_subparsers(dest="command", required=True)

    scan = sub.add_parser("scan", help="exhaustive site scan (sites/candidates/hits)")
    scan.add_argument("--data", required=True)
    scan.set_defaults(func=cmd_scan)

    label = sub.add_parser("label", help="derive truth tables from hits + rules.json")
    label.add_argument("--data", required=True)
    label.set_defaults(func=cmd_label)

    check = sub.add_parser("check", help="self checks on a generated dataset")
    check.add_argument("--data", required=True)
    check.set_defaults(func=cmd_check)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
