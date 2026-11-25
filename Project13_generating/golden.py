"""Golden digests: did a code change silently alter the generated data?

`tests/golden.json` stores, for every preset, one sha256 per generated file plus
an aggregate digest:

    {"v0": {"sequences.fasta": "...", ..., "digest": "..."}, ...}

Per-file granularity matters: without it a failure only says "something changed";
with it the message names the file (e.g. "v1: tree.nwk changed"), which is what a
person actually needs to act on.

Refresh it deliberately after an intended change::

    python -m Project13_generating.golden --write tests/golden.json

and check it in CI / before a submission::

    python -m Project13_generating.golden --check tests/golden.json

中文说明：
给生成的数据算"出厂指纹"：判断代码改动有没有悄悄改变数据。

`tests/golden.json` 里，**每个预设、每个生成文件**各存一个 sha256，另加一个总指纹。
为什么要分文件：只存总指纹时，失败信息只能告诉你"数据变了"；分文件后能直接指出
是哪个文件变了（例如 `v1: tree.nwk changed`），这才是能照着修的信息。

确实要改数据时，才主动刷新基线（--write）；平时（提交前 / 每次跑测试）用它核对（--check）。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import uuid
from pathlib import Path

# 参与指纹的文件清单：生成阶段写出的全部文件（顺序固定，不能随意调整）
GENERATED_FILES = ("sequences.fasta", "tree.nwk", "refs.tsv", "groups.tsv",
                   "config.json", "rules.json", "scenarios.json", "meta.json")


def file_digests(directory: Path) -> dict[str, str]:
    """逐文件算 sha256；缺文件直接报错（说明生成没跑完）。

    中文说明：逐文件算 sha256；缺文件直接报错（说明生成没跑完）。
    """
    digests: dict[str, str] = {}
    for name in GENERATED_FILES:
        path = directory / name
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing; generation did not finish")
        digests[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return digests


def dataset_digest(directory: Path) -> str:
    """sha256 over the generated files, name and content, in a fixed order.

    中文说明：算一个数据集的**总**指纹（把各文件的名字与哈希按固定顺序拼起来再哈希）。
    为什么要带文件名：否则"改名"这种改动不会被发现。
    """
    aggregate = hashlib.sha256()
    for name, value in file_digests(directory).items():
        aggregate.update(name.encode("utf-8"))
        aggregate.update(b"\0")
        aggregate.update(value.encode("ascii"))
        aggregate.update(b"\0")
    return aggregate.hexdigest()


def build_digests(presets: list[str] | None = None, seed: int = 13,
                  scratch: Path | None = None) -> dict[str, dict[str, str]]:
    """Generate each preset into a scratch directory and digest the result.

    The scratch root defaults to `out/_golden` (inside the workspace) rather than
    the system temp dir, so it works the same under a file sandbox.

    中文说明：
    把指定预设重新生成到临时目录，逐文件算指纹后删除临时目录。
    临时目录默认放在工作区的 `out/_golden` 下（不是系统临时目录），
    这样在文件沙箱环境里也能正常工作。
    """
    from .cli import build_dataset
    from .config import PRESETS

    names = presets or sorted(PRESETS)
    unknown = [name for name in names if name not in PRESETS]
    if unknown:
        raise ValueError(f"unknown preset(s) {unknown}; expected {sorted(PRESETS)}")
    root = Path(scratch) if scratch else Path("out/_golden")
    work = root / uuid.uuid4().hex
    try:
        digests: dict[str, dict[str, str]] = {}
        for name in names:
            directory = work / name
            build_dataset(PRESETS[name](seed), directory)
            per_file = file_digests(directory)
            per_file["digest"] = dataset_digest(directory)
            digests[name] = per_file
        return digests
    finally:
        shutil.rmtree(work, ignore_errors=True)
        try:
            root.rmdir()                      # 只有临时根目录空了才会成功，失败无所谓
        except OSError:
            pass


def compare(expected: dict, actual: dict) -> list[str]:
    """Human readable list of differences (empty when everything matches).

    Names the file that differs, e.g. "v1: tree.nwk changed".

    中文说明：比对两套指纹，返回可读的差异清单（空列表表示完全一致）。
    差异信息会指名道姓到文件，例如 `v1: tree.nwk changed`。
    兼容旧格式：如果某个预设存的是单个字符串，就只比总指纹。
    """
    problems: list[str] = []
    for name in sorted(expected):
        if name not in actual:
            problems.append(f"{name}: missing from the fresh run")
            continue
        stored, fresh = expected[name], actual[name]
        if isinstance(stored, str) or isinstance(fresh, str):     # 旧格式：整包一个哈希
            stored_digest = stored if isinstance(stored, str) else stored.get("digest")
            fresh_digest = fresh if isinstance(fresh, str) else fresh.get("digest")
            if stored_digest != fresh_digest:
                problems.append(f"{name}: digest {str(fresh_digest)[:12]} != stored {str(stored_digest)[:12]}")
            continue
        for file_name in GENERATED_FILES:
            if file_name not in stored:
                problems.append(f"{name}: no stored digest for {file_name}")
            elif file_name not in fresh:
                problems.append(f"{name}: {file_name} missing from the fresh run")
            elif stored[file_name] != fresh[file_name]:
                problems.append(f"{name}: {file_name} changed")
        if stored.get("digest") != fresh.get("digest"):
            problems.append(f"{name}: aggregate digest changed")
    for name in sorted(set(actual) - set(expected)):
        problems.append(f"{name}: no stored digest")
    return problems


def merge_into(target: Path, digests: dict[str, dict[str, str]]) -> dict:
    """Merge fresh digests into whatever the target file already holds.

    Writing a subset (`--presets v0`) must not silently delete the baselines of
    the other presets, so the stored file is read back and updated, not replaced.

    中文说明：把新指纹**合并**进目标文件里已有的内容。
    只写一个子集（`--presets v0`）时，不能把其它预设的基线悄悄删掉，
    所以先读回原文件再更新，而不是整份覆盖。
    """
    stored: dict = {}
    if target.exists():
        try:
            loaded = json.loads(target.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            loaded = {}
        if isinstance(loaded, dict):
            stored = loaded
    stored.update(digests)
    return stored


def main(argv: list[str] | None = None) -> int:
    """命令行入口：--write 刷新基线，--check 核对基线，都不给就只打印指纹。

    中文说明：命令行入口：--write 刷新基线，--check 核对基线，都不给就只打印指纹。
    """
    parser = argparse.ArgumentParser(prog="Project13_generating.golden", description=__doc__.splitlines()[0])
    parser.add_argument("--write", metavar="PATH",
                        help="write fresh digests to PATH (merges with presets already in the file)")
    parser.add_argument("--check", metavar="PATH", help="compare against PATH")
    parser.add_argument("--presets", help="comma separated subset (default: all)")
    args = parser.parse_args(argv)
    presets = [part.strip() for part in args.presets.split(",")] if args.presets else None
    digests = build_digests(presets)
    if args.write:
        target = Path(args.write)
        target.parent.mkdir(parents=True, exist_ok=True)
        merged = merge_into(target, digests)
        target.write_text(json.dumps(merged, indent=2, sort_keys=True) + "\n", encoding="utf-8",
                          newline="\n")
        for name in sorted(digests):
            print(f"{name}\t{digests[name]['digest']}")
        print(f"wrote {target} ({len(digests)} refreshed, {len(merged)} stored)")
        return 0
    if args.check:
        stored = json.loads(Path(args.check).read_text(encoding="utf-8"))
        problems = compare(stored, digests)
        for item in problems:
            print(f"CHANGED: {item}")
        if problems:
            return 1
        print(f"all {len(digests)} digests match {args.check}")
        return 0
    for name in sorted(digests):
        print(f"{name}\t{digests[name]['digest']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
