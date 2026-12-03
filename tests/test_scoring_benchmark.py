"""Detection metrics, source parity and published evidence for scoring experiment 1."""
import csv
import unittest

import numpy as np

from Project13_scoring.cfd import load_cfd_tables
from Project13_scoring_benchmark import PUBLISHED
from Project13_scoring_benchmark.benchmark import pair_score, read_sites, subsets
from Project13_scoring_benchmark.metrics import cluster_interval, detection_metrics


class ScoringBenchmarkTests(unittest.TestCase):
    def test_ties_and_score_orientation(self):
        labels, scores = np.array([1, 0, 1, 0]), np.array([.9, .8, .8, .1])
        result = detection_metrics(labels, scores)
        swapped = detection_metrics(labels[[0, 2, 1, 3]], scores[[0, 2, 1, 3]])
        self.assertAlmostEqual(result["auc"], .875)
        self.assertAlmostEqual(result["ap"], 5/6)
        self.assertEqual(result["ap"], swapped["ap"])
        constant = detection_metrics(labels, np.ones(4))
        self.assertEqual(constant["auc"], .5)
        self.assertEqual(constant["ap"], .5)

    def test_auc_matches_pairwise_rank_definition(self):
        rng = np.random.default_rng(47)
        labels, scores = rng.integers(0, 2, 200), rng.integers(0, 6, 200)
        positive, negative = scores[labels == 1], scores[labels == 0]
        differences = positive[:, None] - negative
        expected = ((differences > 0).sum() + .5*(differences == 0).sum()) / differences.size
        self.assertAlmostEqual(detection_metrics(labels, scores)["auc"], expected)

    def test_bootstrap_keeps_whole_spacer_groups(self):
        groups = np.array(["A", "A", "B", "B", "B"])
        draws = []
        def statistic(indices):
            draws.append(indices)
            self.assertEqual(np.count_nonzero(indices == 0), np.count_nonzero(indices == 1))
            self.assertEqual(np.count_nonzero(indices == 2), np.count_nonzero(indices == 3))
            self.assertEqual(np.count_nonzero(indices == 3), np.count_nonzero(indices == 4))
            return float(indices.mean())
        first = cluster_interval(groups, statistic, repeats=40)
        self.assertEqual(first, cluster_interval(groups, statistic, repeats=40))
        self.assertEqual(len(draws), 80)

    def test_published_sites_and_metrics_match_current_cfd(self):
        rows, tables = read_sites(PUBLISHED / "detection.csv"), load_cfd_tables()
        self.assertEqual(len(rows), 26052)
        self.assertEqual(sum(r["detected"] for r in rows), 154)
        self.assertEqual(len({r["guide_id"] for r in rows}), 27)
        self.assertEqual(len({r["guide_id"][:20] for r in rows}), 26)
        for row in rows:
            cfd, mismatches = pair_score(row["guide_id"][:20], row["target_seq"], tables)
            self.assertAlmostEqual(cfd, row["cfd"], places=12)
            self.assertAlmostEqual(cfd, row["published_cfd"], places=10)
            self.assertEqual(mismatches, row["mismatches"])
        with (PUBLISHED / "metrics.csv").open(encoding="utf-8", newline="") as handle:
            published = list(csv.DictReader(handle))
        for subset, data in subsets(rows).items():
            for method, scores in [("CFD", [r["cfd"] for r in data]),
                                   ("Mismatch_count", [-r["mismatches"] for r in data])]:
                values = detection_metrics([r["detected"] for r in data], scores)
                for metric in ("auc", "ap"):
                    expected = next(r for r in published if (r["subset"],r["method"],r["metric"])
                                    == (subset,method,metric))
                    self.assertAlmostEqual(values[metric], float(expected["value"]), places=12)
                    self.assertEqual(len(data), int(expected["n"]))


if __name__ == "__main__":
    unittest.main()
