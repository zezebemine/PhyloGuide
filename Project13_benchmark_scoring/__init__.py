"""CFD detection evidence and controlled CTSI/F ranking benchmarks."""
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent
PUBLISHED = PACKAGE_ROOT / "data" / "published"
RESULTS_ROOT = PACKAGE_ROOT / "results"
DEFAULT_IMAGE = PACKAGE_ROOT.parent / "benchmark_figures" / "scoring_benchmark1.png"
