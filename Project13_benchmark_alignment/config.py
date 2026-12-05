"""Paths and measurement settings shared by the public runner and CLI."""

from dataclasses import dataclass
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = PACKAGE_ROOT.parent
DATA_ROOT = PACKAGE_ROOT / "data"
REAL_DATA = DATA_ROOT / "real"
PUBLISHED_DATA = PROJECT_ROOT / "benchmark_results" / "results" / "alignment"
RESULTS_ROOT = PACKAGE_ROOT / "results"
TOOLS_ROOT = PACKAGE_ROOT / "tools"
FIGURES_ROOT = PROJECT_ROOT / "benchmark_results" / "figures"
METHODS = ("exhaustive", "indexed", "swoffinder", "blast")


@dataclass(frozen=True)
class BenchmarkConfig:
    """Run the same frozen inputs against the currently installed search code."""

    data_root: Path = DATA_ROOT
    results_root: Path = RESULTS_ROOT
    swoffinder: Path = TOOLS_ROOT / "SWOffinder"
    blast_bin: Path = TOOLS_ROOT / "ncbi-blast-2.17.0+" / "bin"
    java: str = "java"
    seeds: tuple[int, ...] = (13, 29, 47)
    repeats: int = 1
    external_repeats: int = 3
    # Repeated timings of one fixed, complete real-data case.
    real_repeats: int = 3
    timeout: float = 900
