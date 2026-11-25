"""Tree-shape tests: parsing, ultrametric checks, LCA, clade lookup, and one
end-to-end run on a topology that is *not* the shipped preset.
"""

import csv
import shutil
import sys
import unittest
import uuid
from dataclasses import replace
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Project13_generating.refscan.cli import main as refscan_main  # noqa: E402
from Project13_generating.config import default_v0  # noqa: E402
from Project13_generating.tree import (  # noqa: E402
    check_same_generations,
    check_ultrametric,
    find_clade,
    lca_of,
    leaf_names,
    parse_newick,
    scale_lengths,
    to_newick,
)

BALANCED = "(((t00:0.03,t01:0.03)wanted:0.01,(t02:0.03,t03:0.03)near:0.01)wanted_near:0.02,(t04:0.03,t05:0.03)far:0.03)root;"
CATERPILLAR = ("(t05:0.06,(t04:0.05,(t03:0.04,(t02:0.03,(t01:0.02,t00:0.02):0.01):0.01):0.01):0.01)root;")
POLYTOMY = "((t00:0.02,t01:0.02)wanted:0.02,(t02:0.02,t03:0.02)near:0.02,(t04:0.02,t05:0.02)far:0.02)root;"
NON_ULTRAMETRIC = "((t00:0.03,t01:0.05)wanted:0.01,(t02:0.03,t03:0.03)near:0.01)wanted_near:0.02;"


class TreeShapeTests(unittest.TestCase):
    def test_roundtrip_preserves_leaves(self):
        for text in (BALANCED, CATERPILLAR, POLYTOMY):
            root = parse_newick(text)
            again = parse_newick(to_newick(root))
            self.assertEqual(leaf_names(root), leaf_names(again), text)

    def test_balanced_is_ultrametric(self):
        depths = {depth for _, depth in check_ultrametric(parse_newick(BALANCED))}
        self.assertEqual(len(depths), 1)
        self.assertEqual(next(iter(depths)), 0.06)

    def test_caterpillar_is_ultrametric(self):
        check_ultrametric(parse_newick(CATERPILLAR))

    def test_non_ultrametric_is_rejected(self):
        with self.assertRaises(ValueError):
            check_ultrametric(parse_newick(NON_ULTRAMETRIC))

    def test_lca(self):
        root = parse_newick(BALANCED)
        self.assertEqual(lca_of(root, ("t00",)).name, "t00")
        self.assertEqual(lca_of(root, ("t00", "t01")).name, "wanted")
        self.assertEqual(lca_of(root, ("t00", "t03")).name, "wanted_near")
        self.assertEqual(lca_of(root, ("t00", "t05")).name, "root")

    def test_clade_lookup(self):
        root = parse_newick(BALANCED)
        self.assertIsNotNone(find_clade(root, ("t00", "t01")))
        self.assertIsNotNone(find_clade(root, ("t00", "t01", "t02", "t03")))
        self.assertIsNone(find_clade(root, ("t00", "t02")))
        self.assertIsNone(find_clade(root, ("t00", "t05")))

    def test_scaling_keeps_ultrametric(self):
        scaled = scale_lengths(BALANCED, 0.5)
        depths = {round(depth, 9) for _, depth in check_ultrametric(parse_newick(scaled))}
        self.assertEqual(len(depths), 1)
        self.assertAlmostEqual(depths.pop(), 0.03, places=9)


class AlternateTopologyRunTests(unittest.TestCase):
    """The shipped preset is balanced; run the whole pipeline on another shape."""

    def setUp(self):
        self.workdir = ROOT / "out" / "_tree_tests" / uuid.uuid4().hex
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.addCleanup(lambda: shutil.rmtree(self.workdir.parent, ignore_errors=True))

    def test_alternate_topology_end_to_end(self):
        """Same taxa and scopes, but a different balanced arrangement of the leaves."""
        from Project13_generating.config import _uniform_tree

        cfg = default_v0(13)
        wanted = ["t00", "t01"]
        near = ["t02", "t03"]
        far = ["t04", "t05", "t06", "t07"]
        # reorder inside each clade: same heights and clades, different topology
        alternate = _uniform_tree(3, 0.02, wanted[::-1], near[::-1], [("far", far[::-1])])
        cfg = replace(cfg, newick=alternate, n_similar_copies=2)
        data = self.workdir / "alt"
        from Project13_generating.cli import build_dataset

        build_dataset(cfg, data)
        self.assertEqual(refscan_main(["scan", "--data", str(data)]), 0)
        self.assertEqual(refscan_main(["label", "--data", str(data)]), 0)
        self.assertEqual(refscan_main(["check", "--data", str(data)]), 0)
        with (data / "wanted" / "truth.tsv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(rows)

    def test_non_clade_scope_is_rejected(self):
        cfg = replace(default_v0(13), scopes={"wanted": ("t00", "t02"), "single": ("t00",)})
        from Project13_generating.cli import build_dataset

        with self.assertRaises(SystemExit):
            build_dataset(cfg, self.workdir / "bad")


class PresetShapeTests(unittest.TestCase):
    """Every shipped preset must be ultrametric, complete and have clade scopes."""

    def test_presets(self):
        from Project13_generating.config import PRESETS

        for name, build in PRESETS.items():
            with self.subTest(preset=name):
                cfg = build(13)
                root = parse_newick(cfg.newick)
                depths = {round(depth, 6) for _, depth in check_ultrametric(root)}
                self.assertEqual(len(depths), 1, f"{name} is not ultrametric")
                grouped = set(cfg.groups["wanted"]) | set(cfg.groups["near"]) | set(cfg.groups["far"])
                self.assertEqual(leaf_names(root), grouped, f"{name}: tree and groups disagree")
                self.assertEqual(len(grouped), sum(len(v) for v in cfg.groups.values()))
                for scope, members in cfg.scopes.items():
                    self.assertIsNotNone(find_clade(root, tuple(members)),
                                         f"{name}: scope {scope} is not a clade")
                self.assertEqual(cfg.depth, next(iter(depths)))
                # "contemporary" is structural: every tip must take the same number
                # of generations, and the config must say how many
                heights = set(check_same_generations(root).values())
                self.assertEqual(len(heights), 1, f"{name}: tips differ in generations")
                self.assertEqual(heights.pop(), cfg.generations)
                self.assertAlmostEqual(cfg.depth, cfg.generations * cfg.per_generation)

    def test_old_uneven_tree_is_rejected(self):
        """The previous v0/v1 shapes gave some lineages fewer generations."""
        old_v0 = ("(((t00:0.03,t01:0.03)wanted:0.01,(t02:0.03,t03:0.03)near:0.01)"
                  "wanted_near:0.02,(t04:0.03,t05:0.03)far:0.03)root;")
        with self.assertRaisesRegex(ValueError, "different generations"):
            check_same_generations(parse_newick(old_v0))

    def test_balanced_builder_refuses_a_non_power_of_two_clade(self):
        from Project13_generating.config import _uniform_tree

        with self.assertRaisesRegex(ValueError, "power of two|needs"):
            _uniform_tree(3, 0.02, ["t00", "t01"], ["t02", "t03"],
                          [("far", ["t04", "t05", "t06"])])

    def test_v2_scales_by_taxa_only(self):
        """v1 -> v2 must differ in the number of taxa, not in gene length or depth."""
        from Project13_generating.config import PRESETS

        v1, v2 = PRESETS["v1"](13), PRESETS["v2"](13)
        self.assertEqual(len(leaf_names(parse_newick(v2.newick))),
                         2 * len(leaf_names(parse_newick(v1.newick))))
        self.assertEqual(v2.depth, v1.depth)
        for gene_v1, gene_v2 in zip(v1.genes, v2.genes):
            self.assertEqual(gene_v1.length, gene_v2.length, gene_v1.name)


if __name__ == "__main__":
    unittest.main()
