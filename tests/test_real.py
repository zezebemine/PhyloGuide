"""real-data import: happy path plus the validations that guard bad input."""

import csv
import json
import shutil
import sys
import unittest
import uuid
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Project13_generating.real import import_real  # noqa: E402

V0 = ROOT / "out" / "v0"
WORK = ROOT / "out" / "_real_tests"


@unittest.skipUnless((V0 / "sequences.fasta").exists(), "dataset not generated")
class RealImportTests(unittest.TestCase):
    def setUp(self):
        self.work = WORK / uuid.uuid4().hex
        self.work.mkdir(parents=True)
        self.addCleanup(lambda: shutil.rmtree(self.work.parent, ignore_errors=True))
        self.source = self.work / "source"
        self.source.mkdir()
        for name in ("sequences.fasta", "tree.nwk", "groups.tsv"):
            shutil.copy(V0 / name, self.source / name)
        config = json.loads((V0 / "config.json").read_text(encoding="utf-8"))
        (self.source / "scopes.json").write_text(json.dumps(config["scopes"]), encoding="utf-8")

    def test_happy_path_writes_the_same_layout(self):
        info = import_real(self.source, self.work / "out", "GENE")
        expected = len((V0 / "groups.tsv").read_text(encoding="utf-8").splitlines()) - 1
        self.assertEqual(info["taxa"], expected)
        for name in ("sequences.fasta", "tree.nwk", "groups.tsv", "refs.tsv",
                     "config.json", "meta.json", "rules.json"):
            self.assertTrue((self.work / "out" / name).exists(), f"{name} was not written")
        self.assertFalse((self.work / "out" / "truth.tsv").exists(),
                         "a real import must not invent labels")
        meta = json.loads((self.work / "out" / "meta.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["mode"], "real")

    def test_tree_taxa_must_match_the_fasta(self):
        (self.source / "tree.nwk").write_text("(t00:0.03,t01:0.03);", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "missing taxa"):
            import_real(self.source, self.work / "out", "GENE")

    def test_scan_label_and_check_run_on_imported_data(self):
        """A real import must survive the same scan/label/check chain."""
        from Project13_generating.refscan.cli import main as refscan_main

        data = self.work / "out"
        import_real(self.source, data, "GENE")
        self.assertEqual(refscan_main(["scan", "--data", str(data)]), 0)
        self.assertEqual(refscan_main(["label", "--data", str(data)]), 0)
        self.assertEqual(refscan_main(["check", "--data", str(data)]), 0)
        truth = data / "wanted" / "truth.tsv"
        self.assertTrue(truth.exists())
        with truth.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(rows)
        self.assertIn("positive_d0", rows[0])
        # and the reference table must not be mistaken for ground truth
        meta = json.loads((data / "meta.json").read_text(encoding="utf-8"))
        self.assertEqual(meta["mode"], "real")
        self.assertIn("not generated", meta["notes"]["truth"])

    def test_tree_and_fasta_must_agree_both_ways(self):
        lines = (self.source / "tree.nwk").read_text(encoding="utf-8").strip()
        (self.source / "tree.nwk").write_text(lines.replace("t05", "t99"), encoding="utf-8")
        with self.assertRaises(ValueError):
            import_real(self.source, self.work / "out", "GENE")

    def test_groups_must_name_known_taxa(self):
        with (self.source / "groups.tsv").open("a", encoding="utf-8") as handle:
            handle.write("t99\tnear\n")
        with self.assertRaisesRegex(ValueError, "unknown taxon"):
            import_real(self.source, self.work / "out", "GENE")

    def test_groups_header_is_optional(self):
        rows = (self.source / "groups.tsv").read_text(encoding="utf-8").splitlines()
        header, body = rows[0], rows[1:]
        self.assertEqual(header.split("\t")[0], "taxon")
        (self.source / "groups.tsv").write_text("\n".join(body) + "\n", encoding="utf-8")
        info = import_real(self.source, self.work / "out", "GENE")
        config = json.loads((self.work / "out" / "config.json").read_text(encoding="utf-8"))
        self.assertEqual(sorted(config["groups"]["wanted"]), ["t00", "t01"])
        self.assertEqual(info["taxa"], len(body))

    def test_scopes_must_name_known_taxa(self):
        (self.source / "scopes.json").write_text(
            json.dumps({"wanted": ["t00"], "wanted_near": ["t00", "nope"], "single": ["t00"]}),
            encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "unknown taxa"):
            import_real(self.source, self.work / "out", "GENE")

    def test_target_gene_must_exist(self):
        with self.assertRaisesRegex(ValueError, "not found in the FASTA"):
            import_real(self.source, self.work / "out", "NOSUCH")

    def test_missing_member_file_is_reported(self):
        (self.source / "groups.tsv").unlink()
        with self.assertRaises(FileNotFoundError):
            import_real(self.source, self.work / "out", "GENE")


if __name__ == "__main__":
    unittest.main()
