
from __future__ import annotations


def rate_for(kind: str, inside: bool, terminal: bool) -> float:
    if kind == "clade_conserved":
        return 0.10 if inside else 1.00
    if kind == "shared_outside":
        return 0.10
    if kind == "taxon_specific":
        return 3.00 if terminal else 1.00
    return 1.00
