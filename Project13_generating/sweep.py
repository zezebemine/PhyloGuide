"""Generate and summarize parameter sweeps through a Python API."""

import itertools
import json
import shutil
import time
from dataclasses import replace
from pathlib import Path

from .config import PRESETS, with_block_plan, with_conservation
from .dataset import build_dataset
from .io import read_table, write_table
from .refscan import prepare_reference_dataset
from .tree import scale_lengths


def _load_grid(grid, factors):
    if grid is None:
        return {
            "depth_factor": [float(value) for value in factors],
            "gc": [None],
            "copies": [None],
            "conservation": [1.0],
            "blocks": [None],
        }
    if isinstance(grid, dict):
        loaded = grid
    else:
        text = str(grid).strip()
        loaded = (
            json.loads(text)
            if text.startswith("{")
            else json.loads(Path(text).read_text(encoding="utf-8"))
        )
    if not isinstance(loaded, dict):
        raise ValueError("grid must be a JSON object")
    unknown = set(loaded) - {
        "depth_factor",
        "gc",
        "copies",
        "conservation",
        "blocks",
    }
    if unknown:
        raise ValueError(f"grid has unknown keys {sorted(unknown)}")
    return {
        "depth_factor": [float(value) for value in loaded.get("depth_factor", [1.0])],
        "gc": [None if value is None else float(value) for value in loaded.get("gc", [None])],
        "copies": [None if value is None else int(value) for value in loaded.get("copies", [None])],
        "conservation": [float(value) for value in loaded.get("conservation", [1.0])],
        "blocks": list(loaded.get("blocks", [None])),
    }


def sweep_datasets(
    output_dir,
    *,
    preset="v0",
    seed=13,
    factors=(0.5, 1.0, 2.0),
    grid=None,
):
    """Generate a parameter sweep, reference tables, and a summary TSV."""
    settings = _load_grid(grid, factors)
    base = PRESETS[preset](seed)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []

    combinations = itertools.product(
        settings["depth_factor"],
        settings["gc"],
        settings["copies"],
        settings["conservation"],
        settings["blocks"],
    )
    for factor, gc, copy_count, conservation, block_plan in combinations:
        name = (
            f"{preset}_d{factor:g}"
            + (f"_gc{gc:g}" if gc is not None else "")
            + (f"_c{copy_count}" if copy_count is not None else "")
            + (f"_k{conservation:g}" if conservation != 1.0 else "")
            + (f"_{block_plan}" if block_plan else "")
        )
        directory = output_dir / f"{name}_s{seed}"
        started = time.perf_counter()
        row = {
            "preset": preset,
            "seed": seed,
            "depth_factor": factor,
            "gc": base.gc if gc is None else gc,
            "copies": base.n_similar_copies if copy_count is None else copy_count,
            "conservation": conservation,
            "blocks": block_plan or "design",
            "candidates": 0,
            "positives_wanted": 0,
            "positives_wanted_near": 0,
            "positives_single": 0,
            "check_ok": 0,
            "seconds": 0.0,
            "error": "",
        }
        try:
            config = replace(
                base,
                newick=scale_lengths(base.newick, factor),
                per_generation=base.per_generation * factor,
                gc=base.gc if gc is None else gc,
                n_similar_copies=(
                    base.n_similar_copies
                    if copy_count is None
                    else copy_count
                ),
            )
            if block_plan and block_plan != "design":
                config = with_block_plan(config, block_plan)
            config = with_conservation(config, conservation)
            build_dataset(config, directory)
            reference_summary = prepare_reference_dataset(directory)
            counts = {
                scope: sum(
                    1
                    for truth_row in read_table(directory / scope / "truth.tsv")
                    if truth_row["positive_d0"] == "1"
                )
                for scope in config.scopes
            }
            row.update(
                {
                    "candidates": reference_summary["scan"]["candidates"],
                    "positives_wanted": counts.get("wanted", 0),
                    "positives_wanted_near": counts.get("wanted_near", 0),
                    "positives_single": counts.get("single", 0),
                    "check_ok": int(reference_summary["check_status"] == 0),
                }
            )
        except (ValueError, OSError) as error:
            shutil.rmtree(directory, ignore_errors=True)
            row["error"] = f"{type(error).__name__}: {error}"
        row["seconds"] = round(time.perf_counter() - started, 3)
        rows.append(row)
        write_table(output_dir / "summary.tsv", list(rows[0]), rows)
    return rows
