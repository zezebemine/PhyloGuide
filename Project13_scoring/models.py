"""Small data records shared by the scoring stages (Python >= 3.10)."""
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Any


@dataclass(frozen=True)
class Guide:
    guide_id: str
    guide_seq: str


@dataclass(frozen=True)
class Annotation:
    gene_id: str
    orthogroup_id: str
    start: int
    end: int
    eligible_target: bool = True
    region_type: str = "gene"
    exon_id: str = ""
    exon_rank: int | None = None
    relative_cds_position: float | None = None
    reference_id: str = ""


@dataclass(frozen=True)
class ReferenceInfo:
    reference_id: str
    species_id: str
    sequence_length: int
    annotations: tuple[Annotation, ...]
    annotation_complete: bool
    assembly_or_source: str = "unspecified"
    coordinate_system: str = "reference_fragment"


@dataclass(frozen=True)
class Hit:
    guide_id: str
    reference_id: str
    species_id: str
    start: int
    end: int
    strand: str
    target_seq: str
    pam: str
    mismatch_count: int
    mismatch_positions: tuple[int, ...]
    physical_site_id: str
    annotations: tuple[Annotation, ...]
    source_reference_ids: tuple[str, ...]
    bulge_type: str = "none"
    bulge_position: int | None = None
    bulge_base: str | None = None
    guide_alignment: str = ""
    target_alignment: str = ""
    mismatch_details: tuple[dict[str, Any], ...] = ()
    alignment_id: str = ""
    transcript_annotations: tuple[dict[str, Any], ...] = ()

    @property
    def bulge_count(self):
        return int(self.bulge_type != "none")


@dataclass(frozen=True)
class SiteCfdResult:
    cfd: float | None
    pam_factor: float
    mismatch_details: tuple[dict[str, Any], ...]
    bulge_factor: float | None = 1.0
    bulge_details: tuple[dict[str, Any], ...] = ()
    score_model: str = "published_cfd"
    status: str = "ok"


@dataclass(frozen=True)
class ClassifiedSite:
    hit: Hit
    cfd_result: SiteCfdResult
    species_scope: str
    is_eligible_target: bool
    is_scope_site: bool
    is_non_target_gene: bool = False
    selected_alignment: bool = True

    # Retain the old result fields for readers of the Python and TSV outputs.
    @property
    def selected_for_aggregation(self):
        return self.selected_alignment and (self.is_eligible_target or self.is_scope_site or self.is_non_target_gene)

    @property
    def selected_for_target(self):
        return self.selected_alignment and self.is_eligible_target

    @property
    def selected_for_scope(self):
        return self.selected_alignment and self.is_scope_site

    @property
    def selected_for_non_target_gene(self):
        return self.selected_alignment and self.is_non_target_gene


@dataclass
class SpeciesScore:
    guide_id: str
    species_id: str
    species_scope: str
    target_data_status: str
    background_status: str
    search_status: str
    exact_target_covered: bool | None
    target_site_count: int = 0
    target_sum: float | None = None
    scope_sum: float | None = None
    non_target_gene_sum: float | None = None
    non_target_gene_site_count: int = 0
    numeric_exact: dict[str, Fraction] = field(default_factory=dict, repr=False)


@dataclass(frozen=True)
class GuideFeatures:
    guide_id: str
    guide_seq: str
    exact_covered_species: int
    wanted_species_count: int
    exact_coverage: float
    gc_fraction: float
    exon_position_summary: tuple[dict[str, Any], ...] = ()
    unwanted_exact_covered_species: int = 0
    unwanted_species_count: int = 0
    unwanted_exact_coverage: float | None = None
    C: float | None = None
    T: float | None = None
    S: float | None = None
    I: float | None = None
    numeric_exact: dict[str, Fraction] = field(default_factory=dict, repr=False)


@dataclass
class GuideScore:
    features: GuideFeatures
    final_score: float
    score_exact: Fraction = field(repr=False)
    final_rank: int = 0
    display_order: int = 0
    eligible: bool = False
    eligible_rank: int | None = None
    reason_codes: tuple[str, ...] = ()


@dataclass
class ScoringResult:
    sites: list[ClassifiedSite]
    species_scores: list[SpeciesScore]
    guides: list[GuideScore]
    run: dict[str, Any]
    diagnostics: list[dict[str, Any]] = field(default_factory=list)
    alignments: list[ClassifiedSite] = field(default_factory=list)
