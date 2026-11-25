"""Independent sequence generation, controlled scenarios and dataset metadata.

DatasetGenerator produces files only; searching and CFD scoring live in their
own packages. Optional reference scanning and rule labels live in .refscan.
The original generator version is retained so dataset fingerprints stay stable.
"""

__version__ = "0.1.0"

from .generator import DatasetGenerator

__all__ = ["DatasetGenerator"]
