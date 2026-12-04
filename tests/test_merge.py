"""Search/scoring contract and biological scoring rules, using published tables."""
import ast
import copy
import csv
import hashlib
import json
from pathlib import Path
import random
import tempfile
import unittest

from Project13_generating.refscan.exhaustive import exhaustive_alignments
from Project13_searching import CandidateSearcher
from Project13_searching.aligner import align_with_gaps
from Project13_scoring import GuideScorer, load_bulge_tables, load_cfd_tables
from Project13_scoring.io import guide_rows, load_search_bundle, site_rows, write_tsv

GUIDE = "GCCGTGTTAGGGTGGGTACA"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reference(ref_id, species, gene, sequence):
    return {"reference_id": ref_id, "species": species, "gene": gene,
            "sequence": sequence}


def task(wanted=("W",), unwanted=("U",)):
    return {"wanted_species": list(wanted), "unwanted_species": list(unwanted),
            "target_gene_ids_by_species": {s: ["target"] for s in (*wanted, *unwanted)}}


def search(genes, definition, bulges=1, seeds=True, edits=3):
    return CandidateSearcher(
        max_edit_distance=edits, max_rna_bulge_nt=bulges,
        max_dna_bulge_nt=bulges, max_total_bulge_nt=bulges,
        use_seed_filter=seeds).run(
            genes, definition["wanted_species"], definition["target_gene_ids_by_species"])


def single_guide(bundle, guide=GUIDE):
    """Choose one real search-generated candidate so manual expectations stay small."""
    bundle = copy.deepcopy(bundle)
    selected = next(g for g in bundle["guides"] if g["guide_seq"] == guide)
    bundle["guides"] = [selected]
    bundle["hits"] = [h for h in bundle["hits"] if h["guide_id"] == selected["guide_id"]]
    return bundle


class MergeTests(unittest.TestCase):
    def test_coefficient_data_preserved(self):
        root = Path(__file__).resolve().parents[1] / "Project13_scoring/data/cfd"
        for filename in ("manifest.json", "bulge_manifest.json"):
            manifest = json.loads((root / filename).read_text(encoding="utf-8"))
            for record in manifest["files"].values():
                self.assertEqual(hashlib.sha256((root / record["path"]).read_bytes()).hexdigest(),
                                 record["sha256"])
        self.assertEqual(len(load_cfd_tables().mismatch_factors), 240)
        self.assertEqual(len(load_bulge_tables().records), 152)

    def test_all_single_gap_positions(self):
        params = {"max_edit_distance": 1}
        for target_length, expected in ((19, 20), (20, 1), (21, 21)):
            alignments = list(align_with_gaps("A" * 20, "A" * target_length, **params))
            self.assertEqual(len(alignments), expected)
            self.assertEqual(len({(a["guide_alignment"], a["target_alignment"])
                                  for a in alignments}), expected)

    def test_rG_dA_uses_complement_of_reported_target(self):
        # Target is in guide-like orientation: target T pairs with RNA G as rG-dA.
        mutated = "T" + GUIDE[1:]
        definition = task()
        bundle = single_guide(search([
            reference("w", "W", "target", GUIDE + "AGG"),
            reference("u", "U", "target", mutated + "AGG"),
        ], definition, bulges=0))
        result = GuideScorer().run(bundle, definition)
        site = next(s for s in result.sites if s.hit.reference_id == "u")
        mismatch = site.cfd_result.mismatch_details[0]
        self.assertEqual((mismatch["position"], mismatch["rna"], mismatch["paired_dna"]),
                         (1, "G", "A"))
        self.assertEqual(site.cfd_result.cfd, load_cfd_tables().get_mismatch_factor(1, "G", "A"))

    def test_max_CFD_can_differ_from_min_edit_choice(self):
        definition = task()
        target = "GGCGTGTTAGGGTGGGTACA"
        bundle = single_guide(search([
            reference("w", "W", "target", GUIDE + "AGG"),
            reference("u", "U", "target", target + "AGG"),
        ], definition))
        result = GuideScorer().run(bundle, definition)
        alternatives = [s for s in result.alignments if s.hit.reference_id == "u"]
        gap_free = next(s for s in alternatives if not s.hit.bulge_count)
        best = next(s for s in result.sites if s.hit.reference_id == "u")
        self.assertEqual(best.hit.bulge_type, "rna")
        self.assertEqual(best.hit.bulge_position, 2)
        self.assertAlmostEqual(gap_free.cfd_result.cfd, 0.695652174)
        self.assertAlmostEqual(best.cfd_result.cfd, 0.933333333333)
        self.assertGreater(best.cfd_result.cfd, gap_free.cfd_result.cfd)
        self.assertEqual(sum(s.selected_alignment for s in alternatives), 1)
        row = result.guides[0].features
        self.assertAlmostEqual(row.S, best.cfd_result.cfd)  # not sum of alternatives
        self.assertEqual(row.unwanted_exact_coverage, 0)

    def test_distinct_PAM_sums_then_species_mean(self):
        definition = task(wanted=("W", "W0"))
        bundle = single_guide(search([
            reference("w1", "W", "target", GUIDE + "AGG"),
            reference("w2", "W", "target", GUIDE + "TGG"),
            reference("w_other", "W", "other", GUIDE + "CGG"),
            reference("w0", "W0", "target", "AT" * 20),
            reference("u", "U", "target", "AT" * 20),
            reference("u_other", "U", "other", GUIDE + "AGG"),
        ], definition, bulges=0))
        result = GuideScorer().run(bundle, definition)
        values = result.guides[0].features
        self.assertEqual(values.C, 0.5)
        self.assertEqual(values.T, 1)  # two loci / two wanted species
        self.assertEqual(values.S, 0)
        self.assertAlmostEqual(values.I, 2 / 3)  # other genes in both groups
        self.assertAlmostEqual(result.guides[0].final_score, 0.3)
        zero_species = next(r for r in result.species_scores if r.species_id == "W0")
        self.assertEqual(zero_species.target_sum, 0)

    def test_both_strands_and_gap_indices(self):
        # A mismatch after the gap is still labelled by the guide index.
        definition = task()
        rna_target = GUIDE[:4] + GUIDE[5:]
        rna_target = rna_target[:8] + ("A" if rna_target[8] != "A" else "C") + rna_target[9:]
        dna_target = GUIDE[:4] + "A" + GUIDE[4:]
        dna_target = dna_target[:10] + ("A" if dna_target[10] != "A" else "C") + dna_target[11:]
        bundle = single_guide(search([
            reference("w", "W", "target", GUIDE + "AGG"),
            reference("rna", "U", "target", "T" + rna_target + "AGG"),
            reference("dna", "U", "other", (dna_target + "AGG").translate(COMPLEMENT)[::-1]),
        ], definition))
        result = GuideScorer().run(bundle, definition)
        for ref_id, kind in (("rna", "rna"), ("dna", "dna")):
            site = next(s for s in result.alignments if s.hit.reference_id == ref_id
                        and s.hit.bulge_type == kind and s.hit.bulge_position == 5)
            self.assertEqual(site.hit.mismatch_positions, (10,))
            self.assertEqual(site.cfd_result.mismatch_details[0]["position"], 10)
            self.assertIsNotNone(site.cfd_result.cfd)
            self.assertEqual(site.hit.strand, "+" if kind == "rna" else "-")
            gap = site.cfd_result.bulge_details[0]
            self.assertEqual(gap["source_position"], 6 if kind == "rna" else 4)

    def test_unknown_bulge_is_retained_and_rank_is_marked(self):
        definition = task()
        bundle = single_guide(search([
            reference("w", "W", "target", "T" + GUIDE + "AGG"),
            reference("u", "U", "target", "AT" * 20),
        ], definition))
        result = GuideScorer().run(bundle, definition)
        unknowns = [s for s in result.alignments if s.cfd_result.cfd is None]
        self.assertTrue(unknowns)
        self.assertTrue(all(not s.selected_alignment for s in unknowns))
        self.assertEqual(result.run["status"], "partial_cfd")
        self.assertEqual(len(result.guides), 1)
        self.assertEqual(guide_rows(result)[0]["ranking_status"], "partial_cfd")
        self.assertNotIn("cfd_complete", guide_rows(result)[0])
        self.assertTrue(any(row["cfd"] is None for row in site_rows(result)))
        self.assertEqual(result.guides[0].features.C, 1)

    def test_seed_filter_matches_exhaustive_search(self):
        rng = random.Random(13)
        definition = task()
        for _ in range(12):
            guide = "".join(rng.choices("ACGT", k=20))
            context = list(guide)
            for position in rng.sample(range(20), 2):
                context[position] = rng.choice("ACGT")
            genes = [reference("w", "W", "target", "T" + guide + "AGG"),
                     reference("u", "U", "target", "C" + "".join(context) + "TGG")]
            seeded = search(genes, definition)
            searcher = CandidateSearcher(use_seed_filter=False)
            searcher.build(genes, definition["wanted_species"], definition["target_gene_ids_by_species"])
            exhaustive = searcher.search(alignment_verifier=exhaustive_alignments)
            def signatures(bundle):
                return {(h["guide_id"], h["physical_site_id"], h["guide_alignment"],
                         h["target_alignment"]) for h in bundle["hits"]}
            self.assertEqual(signatures(seeded), signatures(exhaustive))

    def test_JSON_and_TSV_handoff_and_output(self):
        definition = task()
        bundle = search([
            reference("w", "W", "target", "T" + GUIDE + "AGG"),
            reference("u", "U", "target", "AT" * 20),
        ], definition)
        expected = GuideScorer().run(bundle, definition)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            path = root / "saved.json"
            path.write_text(json.dumps(bundle), encoding="utf-8")
            actual = GuideScorer().run(load_search_bundle(path), definition, output_dir=root / "out")
            for name in ("guides", "hits", "references"):
                write_tsv(root / f"{name}.tsv", bundle[name], tuple(bundle[name][0]))
            (root / "search_meta.json").write_text(json.dumps(bundle["search_meta"]), encoding="utf-8")
            tsv_result = GuideScorer().run(load_search_bundle(root), definition)
            self.assertEqual([g.final_score for g in expected.guides], [g.final_score for g in actual.guides])
            self.assertEqual([g.final_score for g in expected.guides], [g.final_score for g in tsv_result.guides])
            self.assertEqual({p.name for p in (root / "out").iterdir()},
                             {"scored_hits.tsv", "skipped_hits.tsv", "species_scores.tsv", "ranked_guides.tsv", "scoring_run.json"})
            with (root / "out/scored_hits.tsv").open(encoding="utf-8") as handle:
                scored = list(csv.DictReader(handle, delimiter="\t"))
            with (root / "out/skipped_hits.tsv").open(encoding="utf-8") as handle:
                skipped = list(csv.DictReader(handle, delimiter="\t"))
            self.assertTrue(all(row["cfd"] not in ("", "NA") for row in scored))
            self.assertTrue(skipped)
            self.assertTrue(all(row["cfd"] == "" and row["selected_alignment"] == "false" for row in skipped))
            self.assertEqual(len(scored) + len(skipped), len(actual.alignments))
            self.assertTrue(all(not site.selected_alignment for site in actual.alignments
                                if site.cfd_result.cfd is None))

    def test_independent_module_imports(self):
        root = Path(__file__).resolve().parents[1]
        modules = {"Project13_generating", "Project13_searching", "Project13_scoring"}
        for module in modules:
            for path in (root / module).rglob("*.py"):
                tree = ast.parse(path.read_text(encoding="utf-8"))
                for node in ast.walk(tree):
                    if isinstance(node, ast.Import):
                        names = [alias.name for alias in node.names]
                    elif isinstance(node, ast.ImportFrom) and node.level == 0:
                        names = [node.module]
                    else:
                        continue
                    self.assertFalse({name.split(".")[0] for name in names} & (modules - {module}), path)
        self.assertFalse((root / "project13").exists())
        self.assertFalse((root / "Project13_scoring/alignment.py").exists())


if __name__ == "__main__":
    unittest.main()
