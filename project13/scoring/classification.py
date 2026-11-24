"""Task-dependent roles. A scope change does not change a site's CFD."""
from .models import ClassifiedSite


def classify_site(hit, cfd_result, task):
    species = hit.species_id
    if species in task["wanted_species"]:
        scope = "wanted"
    elif species in task["unwanted_species"]:
        scope = "unwanted"
    else:
        return ClassifiedSite(hit, cfd_result, "excluded", False, False)

    target_genes = set(task["target_gene_ids_by_species"][species])
    target_annotations = [a for a in hit.annotations
                          if a.gene_id in target_genes and a.orthogroup_id == task["target_orthogroup"]]
    eligible_target = any(a.eligible_target for a in target_annotations)
    other_gene = any(a.gene_id and a.gene_id not in target_genes for a in hit.annotations)
    return ClassifiedSite(hit, cfd_result, scope,
        scope == "wanted" and eligible_target,
        scope == "unwanted" and bool(target_annotations),
        is_non_target_gene=other_gene)
