"""Verify the file boundary from generated exon records to search and scoring."""
import json
from pathlib import Path
import tempfile
import unittest

from Project13_generating import DatasetGenerator
from project13_ui import run
from project13_ui.pipeline import load_generated_inputs


class GenerationMergeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root = Path(cls.temp.name)
        cls.dataset = cls.root / "dataset"
        cls.info = DatasetGenerator("v0", 13).run(cls.dataset)

    def test_generation_stays_separate_from_search_and_truth(self):
        self.assertEqual(self.info, {"exons": 72, "taxa": 8})
        self.assertTrue((self.dataset / "sequences.fasta").exists())
        self.assertFalse((self.dataset / "hits.tsv").exists())
        self.assertFalse((self.dataset / "truth.tsv").exists())

    def test_each_exon_stays_a_separate_coding_reference(self):
        genes, definition = load_generated_inputs(self.dataset)
        self.assertEqual(len(genes), 72)
        self.assertEqual(len({g["reference_id"] for g in genes}), 72)
        self.assertEqual(len(definition["wanted_species"]), 2)
        self.assertEqual(len(definition["unwanted_species"]), 6)
        self.assertEqual({g["gene"] for g in genes}, {"GENE", "BG1", "BG2"})
        for gene in genes:
            self.assertEqual(gene["coordinate_system"], "reference_fragment")
            self.assertEqual(gene["transcripts"][0]["cds"], [(0, len(gene["sequence"]))])

    def test_selected_scope_defines_wanted_and_its_complement(self):
        for scope, expected in (("wanted", 2), ("wanted_near", 4), ("single", 1)):
            genes, definition = load_generated_inputs(self.dataset, scope)
            wanted, unwanted = map(set, (definition["wanted_species"], definition["unwanted_species"]))
            self.assertEqual(len(wanted), expected)
            self.assertFalse(wanted & unwanted)
            self.assertEqual(wanted | unwanted, {g["species"] for g in genes})
            self.assertEqual(set(definition["target_gene_ids_by_species"]), wanted | unwanted)

    def test_generated_data_runs_through_search_and_scoring(self):
        genes, definition = load_generated_inputs(self.dataset)
        output = self.root / "run"
        result = run(self.dataset, output_dir=output)
        bundle = json.loads((output / "bundle.json").read_text(encoding="utf-8"))
        self.assertEqual(len(result.guides), len(bundle["guides"]))
        self.assertGreater(len(result.guides), 0)
        self.assertEqual(result.run["species_mean_denominators"], {"T": 2, "S": 6, "I": 8})
        self.assertTrue((output / "scoring/ranked_guides.tsv").exists())
        self.assertEqual(json.loads((output / "task.json").read_text(encoding="utf-8")), definition)
        self.assertEqual(json.loads((output / "genes.json").read_text(encoding="utf-8"))[0]["reference_id"],
                         genes[0]["reference_id"])


if __name__ == "__main__":
    unittest.main()
