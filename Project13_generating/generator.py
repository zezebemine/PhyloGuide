"""Small class entry point for the existing data generator."""
from pathlib import Path

from .config import PRESETS


class DatasetGenerator:
    def __init__(self, preset="v0", seed=13):
        self.config = PRESETS[preset](seed)

    def run(self, output_dir):
        from .cli import build_dataset

        return build_dataset(self.config, Path(output_dir))
