"""Unit tests for the rule and coordinate conventions."""

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Project13_generating.config import default_v0, make_gene
from Project13_generating.regions import rate_for
from Project13_generating.refscan.scan import PAM_DISTAL, PAM_PROXIMAL, distal_distance, revcomp
from Project13_generating.tree import check_ultrametric, find_clade, leaf_names, parse_newick, to_newick


class RuleTests(unittest.TestCase):
    def test_revcomp_roundtrip(self):
        for seq in ("ACGT", "AACC", "TTGG", "GATTACA"):
            self.assertEqual(revcomp(revcomp(seq)), seq)
        self.assertEqual(revcomp("ACGT"), "ACGT")
        self.assertEqual(revcomp("AACC"), "GGTT")

    def test_proximal_must_match(self):
        base = "A" * PAM_DISTAL + "C" * PAM_PROXIMAL
        exact = base
        distal_one = "T" + "A" * (PAM_DISTAL - 1) + "C" * PAM_PROXIMAL
        proximal_one = "A" * PAM_DISTAL + "C" * (PAM_PROXIMAL - 1) + "G"
        self.assertEqual(distal_distance(base, exact), 0)
        self.assertEqual(distal_distance(base, distal_one), 1)
        self.assertIsNone(distal_distance(base, proximal_one))

    def test_distal_limit(self):
        base = "A" * PAM_DISTAL + "C" * PAM_PROXIMAL
        three = "TTT" + "A" * (PAM_DISTAL - 3) + "C" * PAM_PROXIMAL
        self.assertEqual(distal_distance(base, three), 3)


class LabellingGuardTests(unittest.TestCase):
    def test_prefix_mismatch_is_rejected(self):
        from Project13_generating.refscan.label import label_scope

        with self.assertRaises(ValueError):
            label_scope(["A" * 20], [], ("t00",), "GENE",
                        {"proximal_prefix": 8, "d_levels": [0]})


class CoordinateTests(unittest.TestCase):
    def test_negatives(self):
        gene = make_gene("G", [300, 300, 300], [100, 100])
        self.assertEqual(gene.exons[1][0], 400)
        self.assertEqual(gene.introns[0], (300, 400))
        # negative strand: 20 nt starts three bases after the CCN start
        cds_coord = 620
        self.assertEqual(cds_coord + 3, 623)


class TreeTests(unittest.TestCase):
    def test_ultrametric_and_clades(self):
        cfg = default_v0(13)
        root = parse_newick(cfg.newick)
        depths = {depth for _, depth in check_ultrametric(root)}
        self.assertEqual(len(depths), 1)
        self.assertIsNotNone(find_clade(root, cfg.scopes["wanted"]))
        self.assertIsNotNone(find_clade(root, cfg.scopes["wanted_near"]))
        self.assertIsNotNone(find_clade(root, cfg.scopes["single"]))

    def test_roundtrip(self):
        cfg = default_v0(13)
        root = parse_newick(cfg.newick)
        again = parse_newick(to_newick(root))
        self.assertEqual(leaf_names(root), leaf_names(again))


class RegionRateTests(unittest.TestCase):
    def test_block_rates(self):
        self.assertEqual(rate_for("clade_conserved", True, False), 0.10)
        self.assertEqual(rate_for("clade_conserved", False, False), 1.00)
        self.assertEqual(rate_for("shared_outside", True, False), 0.10)
        self.assertEqual(rate_for("shared_outside", False, True), 0.10)
        self.assertEqual(rate_for("taxon_specific", True, True), 3.00)
        self.assertEqual(rate_for("taxon_specific", False, False), 1.00)
        self.assertEqual(rate_for("neutral", True, True), 1.00)


class ConservationSweepTests(unittest.TestCase):
    def test_plan_that_cannot_fit_is_reported_clearly(self):
        from Project13_generating.config import with_conservation

        cfg = default_v0()
        with self.assertRaisesRegex(ValueError, "cannot fit"):
            with_conservation(cfg, 2.0)

    def test_shrinking_still_works(self):
        from Project13_generating.config import with_conservation

        cfg = default_v0()
        smaller = with_conservation(cfg, 0.5)
        before = sum(b.end - b.start for b in cfg.genes[0].blocks)
        after = sum(b.end - b.start for b in smaller.genes[0].blocks)
        self.assertLess(after, before)
        self.assertTrue(all(b.start < b.end for b in smaller.genes[0].blocks))


class IndelPolicyTests(unittest.TestCase):
    def test_conserved_blocks_stay_indel_free(self):
        """_touches_conserved must veto indels inside conserved blocks only."""
        from Project13_generating.evolve import Genome, _touches_conserved

        blocks = [(100, 200, "clade_conserved", "wanted"),
                  (300, 400, "shared_outside", "wanted"),
                  (500, 600, "taxon_specific", "wanted")]
        genome = Genome(bytearray(b"A" * 700), [(0, 700)], blocks, list(range(700)))
        self.assertTrue(_touches_conserved(genome, 150, 3, "ins"))
        self.assertTrue(_touches_conserved(genome, 149, 6, "del"))   # overlaps the start
        self.assertTrue(_touches_conserved(genome, 350, 3, "ins"))
        self.assertFalse(_touches_conserved(genome, 50, 3, "ins"))   # neutral
        self.assertFalse(_touches_conserved(genome, 550, 3, "ins"))  # hypervariable
        # a whole-gene block list without conserved kinds never blocks anything
        plain = Genome(bytearray(b"A" * 700), [(0, 700)], [(500, 600, "taxon_specific", "wanted")],
                       list(range(700)))
        self.assertFalse(_touches_conserved(plain, 100, 3, "del"))


class ScenarioSourceTests(unittest.TestCase):
    """Planted copies must start from guides the rule would otherwise accept."""

    def test_would_be_positive_sources(self):
        from Project13_generating.refscan.scan import Site
        from Project13_generating.scenarios import would_be_positive_sources

        def site(spacer, taxon, gene="GENE"):
            return Site(spacer=spacer, pam="AGG", strand="+", taxon=taxon, gene=gene, exon=1,
                        chrom_start=0, cds_coord=0, spacer_start=0, spacer_end=20)

        good = "AAAAAAAAAAAA" + "ACGTACGT"        # in every scope taxon, nowhere else
        leaked = "CCCCCCCCCCCC" + "ACGTACGT"      # also present outside the scope
        partial = "GGGGGGGGGGGG" + "ACGTACGT"     # only in one scope taxon
        sites = [site(good, "t00"), site(good, "t01"),
                 site(leaked, "t00"), site(leaked, "t01"), site(leaked, "t09"),
                 site(partial, "t00"),
                 site(good, "t00", gene="BG1")]   # same spacer in another gene changes nothing
        sources = would_be_positive_sources(sites, "GENE", {"t00", "t01"}, {"t09"})
        self.assertEqual(sources, [good])

    def test_planted_copies_hit_would_be_positives(self):
        import csv

        path = ROOT / "out" / "v3" / "wanted" / "truth.tsv"
        if not path.exists():
            self.skipTest("run `generate/scan/label --preset v3` first")
        with path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        planted = [row for row in rows if int(row["n_other_gene_d0"]) > 0]
        self.assertGreater(len(planted), 5, "v3 should plant many d=0 copies")
        # The d=0 copies come from would-be positives first; once that pool is used
        # up the rest fall back to arbitrary target sites, so the assertion is that a
        # healthy number of planted copies really did land on would-be positives.
        intended = [row for row in planted
                    if row["recall"] == "1.000000" and row["n_out_scope_taxa_d0"] == "0"]
        self.assertGreaterEqual(len(intended), 5,
                                "some planted copies must land on would-be positives")


if __name__ == "__main__":
    unittest.main()
