"""Configured scope stays unchanged; the tree displays scored evidence."""
from dataclasses import replace
import json
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree

from PhyloGuide import plot_coverage, run
from PhyloGuide.coverage import coverage_data
from PhyloGuide.pipeline import load_generated_inputs


GUIDE = "GATCGTACATGCTAGTACGA"
SEARCH = dict(max_edit_distance=0, max_rna_bulge_nt=0,
              max_dna_bulge_nt=0, max_total_bulge_nt=0)


class CoverageTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.dataset = self.root / "dataset"
        self.dataset.mkdir()
        self.tree = self.dataset / "tree.nwk"
        self.tree.write_text("(((A:1,B:1)ab:1,C:2)abc:1,D:3)root;", encoding="utf-8")
        (self.dataset / "config.json").write_text(json.dumps(dict(
            target_gene="GENE", scopes=dict(wanted=["A", "B"], single=["A"])
        )), encoding="utf-8")
        records = [(s, "GENE", GUIDE if s != "D" else "T"*20) for s in "ABCD"]
        self.write_references(records)

    def write_references(self, records):
        fasta, refs = [], ["reference_id\tspecies_id\tgene_id\tsequence_length\tassembly_or_source"]
        for species, gene, seq in records:
            ref = species+"_"+gene
            fasta.append(f">reference_id={ref}\n{seq}AGG\n")
            refs.append(f"{ref}\t{species}\t{gene}\t23\tcontrolled")
        (self.dataset / "sequences.fasta").write_text("".join(fasta), encoding="utf-8")
        (self.dataset / "refs.tsv").write_text("\n".join(refs)+"\n", encoding="utf-8")

    def test_configured_species_groups_do_not_change_with_tree_topology(self):
        _, original = load_generated_inputs(self.dataset)
        self.tree.write_text("(((A:1,C:1)ab:1,B:2)abc:1,D:3)root;", encoding="utf-8")
        _, current = load_generated_inputs(self.dataset)
        self.assertEqual(original, current)
        self.assertEqual(current["wanted_species"], ["A", "B"])
        self.assertEqual(current["unwanted_species"], ["C", "D"])
        self.assertNotIn("scope_node", current)

    def test_scoring_stays_unchanged_and_coverage_is_exported(self):
        result = run(self.dataset, output_dir=self.root/"run", search_config=SEARCH)
        first = next(s for s in result.guides if s.features.guide_seq == GUIDE)
        self.assertAlmostEqual(first.final_score, 1/3)
        svg = ElementTree.parse(self.root/"run/coverage/top_guide.svg")
        self.assertEqual(svg.getroot().tag, "{http://www.w3.org/2000/svg}svg")
        html = (self.root/"run/coverage/coverage.html").read_text(encoding="utf-8")
        self.assertIn('id="guide"', html)

    def test_coverage_distinguishes_approximate_target_and_other_gene_hit(self):
        records = [(s, "GENE", GUIDE if s in "AB" else
                    "A"+GUIDE[1:] if s == "C" else "T"*20) for s in "ABCD"]
        records.append(("D", "OTHER", GUIDE))
        self.write_references(records)
        result = run(self.dataset, output_dir=self.root/"coverage",
                     search_config={**SEARCH, "max_edit_distance": 1})
        guide = next(g for g in coverage_data(result) if g["sequence"] == GUIDE)
        self.assertEqual(guide["species"]["A"]["target_status"], "exact")
        self.assertEqual(guide["species"]["C"]["target_status"], "approximate")
        self.assertEqual(guide["species"]["D"]["target_status"], "none")
        self.assertEqual(guide["species"]["D"]["other_sites"], 1)

    def test_unavailable_cfd_is_displayed_as_unknown_not_an_absent_target(self):
        result = run(self.dataset, output_dir=self.root/"unknown", search_config=SEARCH)
        hit = next(s for s in result.alignments if s.hit.species_id == "C")
        unknown = replace(hit, cfd_result=replace(hit.cfd_result, cfd=None))
        result.alignments = [unknown if s is hit else s for s in result.alignments]
        for row in result.species_scores:
            if row.guide_id == hit.hit.guide_id and row.species_id == "C":
                row.exact_target_covered = False
                row.target_site_count = 0
                row.scope_sum = 0
        result.run["unsupported_guide_ids"] = [hit.hit.guide_id]
        guide = next(g for g in coverage_data(result) if g["guide_id"] == hit.hit.guide_id)
        self.assertEqual(guide["species"]["C"]["target_status"], "unscored")
        self.assertTrue(guide["species"]["C"]["unknown_cfd"])
        self.assertFalse(guide["complete"])
        self.assertTrue(plot_coverage(self.tree, result, self.root/"partial").exists())


if __name__ == "__main__":
    unittest.main()
