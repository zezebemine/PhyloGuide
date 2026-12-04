"""Independent sequence generation, controlled scenarios and dataset metadata.

DatasetGenerator produces files only; searching and CFD scoring live in their
own packages. Optional reference scanning and rule labels live in .refscan.
The original generator version is retained so dataset fingerprints stay stable.
"""

__version__ = "0.1.0"

from .generator import DatasetGenerator
from .dataset import build_dataset
from .real import import_real as import_real_dataset
from .sweep import sweep_datasets

__all__ = [
    "DatasetGenerator",
    "build_dataset",
    "sweep_datasets",
    "import_real_dataset",
]
