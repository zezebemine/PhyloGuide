"""User entry point for scoring a search bundle and exporting its results."""

from .io import write_results
from .pipeline import score_guides


class GuideScorer:
    """Run the existing scoring pipeline with a stored configuration."""

    def __init__(self, scoring_config=None):
        self.scoring_config = {} if scoring_config is None else dict(scoring_config)

    def run(self, bundle, target_definition, *, output_dir=None):
        """Score a compatible bundle and optionally write the result tables."""
        result = score_guides(
            guides=bundle["guides"],
            hits=bundle["hits"],
            references=bundle["references"],
            search_meta=bundle["search_meta"],
            target_definition=target_definition,
            scoring_config=self.scoring_config,
        )
        if output_dir is not None:
            write_results(result, output_dir)
        return result
