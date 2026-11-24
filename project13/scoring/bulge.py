"""Empirical single-bulge lookup, separate from the published CFD tables.

The project transfers the source nominal MutatedSequence alignments to
fixed 20nt guides using distance to PAM. These nominal mutation sequences
do not establish the full expressed sgRNA lengths. Position transfer and
multiplication with mismatch/PAM factors are project model assumptions.
No missing key is assigned 0 or 1.
"""
import csv
import json
from pathlib import Path

DEFAULT_BULGE_MANIFEST = Path(__file__).resolve().parents[1] / "data" / "cfd" / "bulge_manifest.json"
RNA_COMPLEMENT = {"A": "U", "T": "A", "C": "G", "G": "C"}


class BulgeTables:
    def __init__(self, records, manifest=None):
        self.manifest = dict(manifest or {})
        self.records = {}
        for raw in records:
            row = dict(raw)
            kind, position, base = row["bulge_type"], int(row["source_position"]), row["rna_base"]
            factor = float(row["factor"])
            key = (kind, position, base)
            self.records[key] = {**row, "source_position": position, "factor": factor}

    def lookup(self, alignment):
        # Nominal source alignment coordinates, not insertion boundaries or
        # claims about expressed RNA: unpaired RNA21 / paired-target DNA20.
        if alignment.bulge_type == "rna":
            source_position = alignment.bulge_position + 1
            rna_base = alignment.bulge_base
            source_length, actual_length = 21, 20
        else:
            source_position = alignment.bulge_position - 1
            rna_base = RNA_COMPLEMENT[alignment.bulge_base]
            source_length, actual_length = 20, 21
        key = (alignment.bulge_type, source_position, rna_base)
        record = self.records.get(key, {"source_position": source_position, "factor": None})
        return {**record, "bulge_type": alignment.bulge_type,
                "bulge_position": alignment.bulge_position, "bulge_base": alignment.bulge_base,
                "source_rna_base": rna_base,
                "source_unpaired_strand_length": source_length,
                "actual_unpaired_strand_length": actual_length,
                "mapping": "pam_anchored_unpaired_base_distance_v1",
                "length_transfer_assumption": True}


def load_bulge_tables(manifest_path=DEFAULT_BULGE_MANIFEST):
    path = Path(manifest_path).resolve()
    manifest = json.loads(path.read_text(encoding="utf-8-sig"))
    table_path = path.parent / manifest["files"]["bulge"]["path"]
    with table_path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return BulgeTables(rows, manifest)
