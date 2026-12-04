"""Reference exhaustive scan, truth labelling and self check (separate from sim).

This package reads files produced by `DatasetGenerator` and writes
`sites.tsv` / `candidates.tsv` / `hits.tsv` / `<scope>/truth.tsv`.  It is kept
separate from the generator so the two can be reviewed, replaced or handed out
independently; the evaluation side must read these files rather than import them.

中文说明：穷举扫描 + 标注 + 自检，独立于生成侧（`sim`）。
它读取 `DatasetGenerator` 写出的文件，产出 sites/candidates/hits 与 truth；
与生成器分开，便于独立评审/替换/分配；评分侧应读这些文件，而不是 import 本包。
"""

__version__ = "0.1.0"

from .api import label_dataset, prepare_reference_dataset, scan_dataset
from .check import check_dataset

__all__ = [
    "scan_dataset",
    "label_dataset",
    "check_dataset",
    "prepare_reference_dataset",
]
