# High-level interface for building and searching CRISPR candidates.

from .aligner import find_candidate_matches
from .candidate_builder import build_index_and_candidates, get_context_extension
from .search_output import flatten_hits, format_references, format_search_meta


class CandidateSearcher:
    """Build a PAM index, search candidates, and format the results."""

    def __init__(
        self,
        max_edit_distance: int = 3,
        max_rna_bulge_nt: int = 1,
        max_dna_bulge_nt: int = 1,
        max_total_bulge_nt: int = 1,
        use_seed_filter: bool = True,
    ):
        get_context_extension(
            max_edit_distance,
            max_rna_bulge_nt,
            max_dna_bulge_nt,
            max_total_bulge_nt,
        )
        if type(use_seed_filter) is not bool:
            raise ValueError("use_seed_filter must be True or False.")

        self.search_parameters = {
            "max_edit_distance": max_edit_distance,
            "max_rna_bulge_nt": max_rna_bulge_nt,
            "max_dna_bulge_nt": max_dna_bulge_nt,
            "max_total_bulge_nt": max_total_bulge_nt,
        }
        self.use_seed_filter = use_seed_filter
        self.index = None
        self.candidates = None
        self.references = None
        self.raw_results = None
        self.results = None

    def build(self, genes, wanted_species, target_genes_by_species):
        """Build the complete PAM index and target-derived candidates."""
        genes = list(genes)
        self.index, self.candidates = build_index_and_candidates(
            genes,
            wanted_species,
            target_genes_by_species,
            **self.search_parameters,
        )
        self.references = format_references(genes)
        self.raw_results = None
        self.results = None
        return self.index, self.candidates

    def search(self):
        """Search all built candidates and return a scoring-oriented bundle."""
        if self.index is None or self.candidates is None:
            raise RuntimeError("build() must be called before search().")

        self.raw_results = find_candidate_matches(
            self.index,
            self.candidates,
            **self.search_parameters,
            use_seed_filter=self.use_seed_filter,
        )
        self.results = {
            "guides": [dict(guide) for guide in self.raw_results["guides"]],
            "hits": flatten_hits(self.raw_results["hits"]),
            "references": [dict(reference) for reference in self.references],
            "search_meta": format_search_meta(
                self.references,
                self.search_parameters,
                self.use_seed_filter,
            ),
        }
        return self.results

    def run(self, genes, wanted_species, target_genes_by_species):
        """Build the index and immediately search all generated candidates."""
        self.build(
            genes=genes,
            wanted_species=wanted_species,
            target_genes_by_species=target_genes_by_species,
        )
        return self.search()
