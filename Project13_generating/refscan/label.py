
from __future__ import annotations

from Project13_generating.rules import DEFAULT_RULE

from .scan import MAX_DISTAL, PAM_PROXIMAL

TRUTH_FIELDS = [
    "spacer", "pam", "strand", "gene", "exon", "representative_taxon",
    "cds_coord", "spacer_start", "spacer_end",
    "n_scope", "n_scope_exact", "recall",
    "n_out_scope_taxa_d0", "n_out_scope_taxa_d1", "n_out_scope_taxa_d2",
    "n_out_scope_sites_d0", "n_out_scope_sites_d1", "n_out_scope_sites_d2",
    "n_other_gene_d0", "n_other_gene_d1", "n_other_gene_d2",
    "positive_d0", "positive_d1", "positive_d2",
]



def label_scope(cands: list[str], hits: list[dict], scope: tuple[str, ...],
                target_gene: str, rule: dict = DEFAULT_RULE) -> list[dict]:
    for hit in hits:
        if not isinstance(hit["distal_mismatches"], int):
            raise TypeError(
                "label_scope expects integer distal_mismatches; convert the TSV columns first "
                "(see refscan.api.label_dataset)")

    scope_set = set(scope)

    prefix = rule.get("proximal_prefix", PAM_PROXIMAL)
    if prefix != PAM_PROXIMAL:
        raise ValueError(
            f"rules.json asks for a {prefix} nt PAM-proximal match but hits.tsv was built "
            f"with {PAM_PROXIMAL} nt; re-run `scan` with a matching rule instead of relabelling"
        )

    levels = rule.get("d_levels", [0, 1, 2])
    if max(levels) > MAX_DISTAL:
        raise ValueError(
            f"rules.json asks for d={max(levels)} but hits.tsv only contains mismatches up to "
            f"d={MAX_DISTAL}; re-run `scan` with a larger max_distal instead of relabelling"
        )

    by_candidate: dict[str, list[dict]] = {}
    for hit in hits:
        by_candidate.setdefault(hit["spacer"], []).append(hit)

    rows: list[dict] = []
    for candidate in cands:
        related = by_candidate.get(candidate, [])

        exact_taxa = {
            hit["taxon"] for hit in related
            if hit["distal_mismatches"] == 0
            and hit["gene"] == target_gene
            and hit["taxon"] in scope_set
        }
        n_scope = len(scope_set)
        coverage = len(exact_taxa) / n_scope if n_scope else 0.0

        counts = {}
        for level in levels:
            outside_taxa = {
                hit["taxon"] for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] == target_gene
                and hit["taxon"] not in scope_set
            }
            outside_sites = sum(
                1 for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] == target_gene
                and hit["taxon"] not in scope_set
            )
            other_genes = {
                hit["gene"] for hit in related
                if hit["distal_mismatches"] <= level and hit["gene"] != target_gene
            }
            counts[level] = (len(outside_taxa), outside_sites, len(other_genes))

        positive = {
            level: int(coverage == 1.0 and counts[level][0] == 0 and counts[level][2] == 0)
            for level in levels
        }

        representative = (
            [h for h in related if h["gene"] == target_gene and h["taxon"] in scope_set and h["distal_mismatches"] == 0]
            or [h for h in related if h["gene"] == target_gene]
            or related
        )
        if not representative:
            continue
        chosen = min(representative, key=lambda h: (h["cds_coord"], h["taxon"], h["strand"]))

        rows.append({
            "spacer": candidate,
            "pam": chosen["pam"],
            "strand": chosen["strand"],
            "gene": chosen["gene"],
            "exon": chosen["exon"],
            "representative_taxon": chosen["taxon"],
            "cds_coord": chosen["cds_coord"],
            "spacer_start": chosen["spacer_start"],
            "spacer_end": chosen["spacer_end"],
            "n_scope": n_scope,
            "n_scope_exact": len(exact_taxa),
            "recall": f"{coverage:.6f}",
            "n_out_scope_taxa_d0": counts[0][0] if 0 in counts else 0,
            "n_out_scope_taxa_d1": counts[1][0] if 1 in counts else 0,
            "n_out_scope_taxa_d2": counts[2][0] if 2 in counts else 0,
            "n_out_scope_sites_d0": counts[0][1] if 0 in counts else 0,
            "n_out_scope_sites_d1": counts[1][1] if 1 in counts else 0,
            "n_out_scope_sites_d2": counts[2][1] if 2 in counts else 0,
            "n_other_gene_d0": counts[0][2] if 0 in counts else 0,
            "n_other_gene_d1": counts[1][2] if 1 in counts else 0,
            "n_other_gene_d2": counts[2][2] if 2 in counts else 0,
            "positive_d0": positive.get(0, 0),
            "positive_d1": positive.get(1, 0),
            "positive_d2": positive.get(2, 0),
        })

    rows.sort(key=lambda row: row["spacer"])
    return rows


def target_definition(scope: tuple[str, ...], all_taxa: tuple[str, ...], target_gene: str) -> dict:
    chosen = set(scope)
    return {
        "target_gene": target_gene,
        "wanted_species": list(scope),
        "unwanted_species": [taxon for taxon in all_taxa if taxon not in chosen],
    }
