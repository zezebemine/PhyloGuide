"""Merge the measured factor levels needed to draw the revised panels B and C."""

from argparse import ArgumentParser
import csv
from pathlib import Path

from .config import METHODS, RESULTS_ROOT
from .plots.guidance import FACTORS
from .utils import write_csv


SUPPLEMENT_AXES = {"pam_density", "mismatches", "off_target_hits"}


def select_rows(path, axes):
    with path.open(newline="") as stream:
        return [row for row in csv.DictReader(stream) if row["axis"] in axes]


def assemble(base, supplement, output):
    levels = {axis: values for axis, _, values in FACTORS}
    rows = select_rows(base, levels.keys() - SUPPLEMENT_AXES)
    rows.extend(select_rows(supplement, SUPPLEMENT_AXES))
    expected = {(axis, value, method) for axis, values in levels.items()
                for value in values for method in METHODS}
    actual = {(row["axis"], float(row["value"]), row["method"]) for row in rows}
    if actual != expected or len(rows) != len(expected):
        raise ValueError("The revised C figure requires one measurement per method and factor level")
    write_csv(output, rows)
    return output


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--supplement", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=RESULTS_ROOT / "guidance_aligned" / "panel_c.csv")
    args = parser.parse_args()
    print(assemble(args.base, args.supplement, args.output))


if __name__ == "__main__":
    main()
