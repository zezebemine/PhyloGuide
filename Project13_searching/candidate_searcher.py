"""High-level interface for building and searching CRISPR candidates."""

import csv
from pathlib import Path

from .aligner import align_with_gaps, find_candidate_matches
from .candidate_builder import (
    build_pam_20nt_index_and_candidates,
    get_context_extension,
)
from .search_output import flatten_hits, format_reference, format_search_meta


def _load_reference_rows(path):
    """Load lightweight reference metadata keyed by reference ID."""
    rows = {}
    with Path(path).open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            reference_id = row["reference_id"]
            if reference_id in rows:
                raise ValueError("reference_id should be unique.")
            rows[reference_id] = row
    return rows


def _make_fasta_reference(header, sequence_parts, reference_rows):
    """Convert one FASTA record and its metadata into a search reference."""
    fields = dict(part.split("=", 1) for part in header.split(";"))
    reference_id = fields.get("reference_id")
    if not reference_id or reference_id not in reference_rows:
        raise ValueError(
            "Each FASTA record must contain a reference_id present in refs.tsv."
        )

    row = reference_rows[reference_id]
    sequence = "".join(sequence_parts).upper()
    if len(sequence) != int(row["sequence_length"]):
        raise ValueError(
            f"Sequence length for {reference_id} does not match refs.tsv."
        )
    return {
        "reference_id": reference_id,
        "species": row["species_id"],
        "gene": row["gene_id"],
        "orthogroup_id": row["gene_id"],
        "sequence": sequence,
        "assembly_or_source": row["assembly_or_source"],
        "coordinate_system": "reference_fragment",
        "annotation_complete": True,
        "transcripts": [
            {
                "transcript_id": reference_id,
                "strand": "+",
                "exons": [(0, len(sequence))],
                "cds": [(0, len(sequence))],
            }
        ],
    }


def iter_fasta_references(fasta_path, references_path):
    """Yield one search reference at a time from FASTA and refs.tsv files."""
    reference_rows = _load_reference_rows(references_path)
    seen_ids = set()
    header = None
    sequence_parts = []

    with Path(fasta_path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    reference = _make_fasta_reference(
                        header, sequence_parts, reference_rows
                    )
                    seen_ids.add(reference["reference_id"])
                    yield reference
                header = line[1:]
                sequence_parts = []
            elif header is None:
                raise ValueError("FASTA sequence data must follow a header.")
            else:
                sequence_parts.append(line)

    if header is not None:
        reference = _make_fasta_reference(
            header, sequence_parts, reference_rows
        )
        seen_ids.add(reference["reference_id"])
        yield reference
    if seen_ids != set(reference_rows):
        raise ValueError("refs.tsv must describe every FASTA record exactly once.")


class CandidateSearcher:
    """Build the 20-nt PAM index, search candidates, and format results."""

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
        self.pam_20nt_index = None
        self.candidates = None
        self.references = None
        self.raw_results = None
        self.results = None

    @property
    def index(self):
        """Compatibility alias for the 20-nt PAM index."""
        return self.pam_20nt_index

    @index.setter
    def index(self, value):
        self.pam_20nt_index = value

    def build(self, genes, wanted_species, target_genes_by_species):
        """Build the 20-nt PAM index while consuming one reference at a time."""
        references = []

        def iter_references():
            for number, gene in enumerate(genes, 1):
                references.append(format_reference(gene, number))
                yield gene

        self.pam_20nt_index = None
        self.candidates = None
        self.references = None
        self.raw_results = None
        self.results = None
        self.pam_20nt_index, self.candidates = build_pam_20nt_index_and_candidates(
            iter_references(),
            wanted_species,
            target_genes_by_species,
            **self.search_parameters,
        )
        self.references = references
        return self.pam_20nt_index, self.candidates

    def build_from_files(
        self,
        fasta_path,
        references_path,
        wanted_species,
        target_genes_by_species,
    ):
        """Stream FASTA records into the 20-nt PAM index."""
        genes = iter_fasta_references(fasta_path, references_path)
        return self.build(genes, wanted_species, target_genes_by_species)

    def search(self, *, alignment_verifier=align_with_gaps):
        """Search all built candidates and return a scoring-oriented bundle."""
        if self.pam_20nt_index is None or self.candidates is None:
            raise RuntimeError("build() must be called before search().")

        self.raw_results = find_candidate_matches(
            self.pam_20nt_index,
            self.candidates,
            **self.search_parameters,
            use_seed_filter=self.use_seed_filter,
            alignment_verifier=alignment_verifier,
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
        """Build the 20-nt PAM index and immediately search all generated candidates."""
        self.build(
            genes=genes,
            wanted_species=wanted_species,
            target_genes_by_species=target_genes_by_species,
        )
        return self.search()

    def run_from_files(
        self,
        fasta_path,
        references_path,
        wanted_species,
        target_genes_by_species,
    ):
        """Stream input files, build the 20-nt PAM index, and search candidates."""
        self.build_from_files(
            fasta_path=fasta_path,
            references_path=references_path,
            wanted_species=wanted_species,
            target_genes_by_species=target_genes_by_species,
        )
        return self.search()
