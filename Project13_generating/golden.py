
from __future__ import annotations

import hashlib
import json
import shutil
import uuid
from pathlib import Path

GENERATED_FILES = ("sequences.fasta", "tree.nwk", "refs.tsv", "groups.tsv",
                   "config.json", "rules.json", "scenarios.json", "meta.json")


def file_digests(directory: Path) -> dict[str, str]:
    digests: dict[str, str] = {}
    for name in GENERATED_FILES:
        path = directory / name
        if not path.exists():
            raise FileNotFoundError(f"{path} is missing; generation did not finish")
        digests[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return digests


def dataset_digest(directory: Path) -> str:
    aggregate = hashlib.sha256()
    for name, value in file_digests(directory).items():
        aggregate.update(name.encode("utf-8"))
        aggregate.update(b"\0")
        aggregate.update(value.encode("ascii"))
        aggregate.update(b"\0")
    return aggregate.hexdigest()


def build_digests(presets: list[str] | None = None, seed: int = 13,
                  scratch: Path | None = None) -> dict[str, dict[str, str]]:
    from .config import PRESETS
    from .dataset import build_dataset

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
            root.rmdir()
        except OSError:
            pass


def compare(expected: dict, actual: dict) -> list[str]:
    problems: list[str] = []
    for name in sorted(expected):
        if name not in actual:
            problems.append(f"{name}: missing from the fresh run")
            continue
        stored, fresh = expected[name], actual[name]
        if isinstance(stored, str) or isinstance(fresh, str):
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


def write_golden(path, presets=None):
    """Generate and merge golden digests into a JSON file."""
    digests = build_digests(presets)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    merged = merge_into(target, digests)
    target.write_text(
        json.dumps(merged, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return digests


def check_golden(path, presets=None):
    """Return differences between stored and freshly generated digests."""
    stored = json.loads(Path(path).read_text(encoding="utf-8"))
    return compare(stored, build_digests(presets))
