"""Per guide/site CFD. Scope and final ranking deliberately live elsewhere."""
import csv
import json
from pathlib import Path

from .models import SiteCfdResult

DEFAULT_MANIFEST = Path(__file__).resolve().parents[1] / "data" / "cfd" / "manifest.json"
DNA_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


class CfdTables:
    def __init__(self, mismatch_factors, pam_factors, manifest=None):
        self.mismatch_factors = dict(mismatch_factors)
        self.pam_factors = dict(pam_factors)
        self.manifest = dict(manifest or {})

    def get_pam_factor(self, pam):
        return self.pam_factors[pam[-2:]]

    def get_mismatch_factor(self, position, rna, paired_dna):
        return self.mismatch_factors[(position, rna, paired_dna)]


def load_cfd_tables(manifest_path=DEFAULT_MANIFEST):
    path = Path(manifest_path).resolve()
    manifest = json.loads(path.read_text(encoding="utf-8-sig"))
    tables = {}
    for kind in ("mismatch", "pam"):
        file_path = path.parent / manifest["files"][kind]["path"]
        with file_path.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        tables[kind] = {
            (int(row["position"]), row["rna"], row["paired_dna"]) if kind == "mismatch"
            else row["pam_key"]: float(row["factor"]) for row in rows
        }
    return CfdTables(tables["mismatch"], tables["pam"], manifest)


def calculate_site_cfd(hit, tables, bulge_tables=None):
    """Score upstream differences; this module never reconstructs an alignment.

    Guide positions and gap coordinates come directly from searching. Bulge
    transfer and the bulge x mismatch x PAM product are project assumptions.
    """
    pam_factor = tables.get_pam_factor(hit.pam)
    value = pam_factor
    details = []
    for difference in hit.mismatch_details:
        mismatch = {
            "position": difference["guide_position"],
            "rna": difference["guide_base"].replace("T", "U"),
            "paired_dna": DNA_COMPLEMENT[difference["target_base"]],
        }
        factor = tables.get_mismatch_factor(
            mismatch["position"], mismatch["rna"], mismatch["paired_dna"]
        )
        value *= factor
        details.append({**difference, **mismatch, "factor": factor})
    bulge_details = ()
    bulge_factor = 1.0
    model = "published_cfd"
    if hit.bulge_count:
        detail = bulge_tables.lookup(hit)
        if detail["factor"] is None:
            return SiteCfdResult(None, pam_factor, tuple(details), None, (detail,),
                                 "doench2016_single_bulge_product_v1", "unsupported_bulge")
        bulge_factor = detail["factor"]
        value *= bulge_factor
        bulge_details = (detail,)
        model = "doench2016_single_bulge_product_v1"
    return SiteCfdResult(value, pam_factor, tuple(details), bulge_factor, bulge_details, model)
