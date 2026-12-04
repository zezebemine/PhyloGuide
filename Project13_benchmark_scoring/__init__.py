"""CFD detection, cleavage intensity and controlled CTSI/F benchmarks."""
from pathlib import Path

PACKAGE_ROOT = Path(__file__).resolve().parent
PUBLISHED = PACKAGE_ROOT / "data" / "published"
FIGURES_ROOT = PACKAGE_ROOT.parent / "benchmark_figures"
RESULTS_ROOT = FIGURES_ROOT / "scoring_results"
DETECTION_RESULTS = RESULTS_ROOT / "experiment1"
INTENSITY_RESULTS = RESULTS_ROOT / "experiment2"
DEFAULT_IMAGE = FIGURES_ROOT / "scoring_benchmark1.png"
