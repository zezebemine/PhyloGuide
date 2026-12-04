"""Small class entry point for the existing data generator."""

from .config import PRESETS, with_block_plan
from .dataset import build_dataset


class DatasetGenerator:
    def __init__(self, preset="v0", seed=13, blocks=None):
        self.config = PRESETS[preset](seed)
        if blocks and blocks != "design":
            self.config = with_block_plan(self.config, blocks)

    def run(self, output_dir):
        return build_dataset(self.config, output_dir)
