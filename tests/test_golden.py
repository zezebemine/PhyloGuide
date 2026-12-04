
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Project13_generating.golden import (  # noqa: E402
    GENERATED_FILES,
    build_digests,
    compare,
    dataset_digest,
    file_digests,
    write_golden,
)

STORED = ROOT / "tests" / "golden.json"


class GoldenDigestTests(unittest.TestCase):
    def test_stored_file_exists_and_lists_every_preset(self):
        from Project13_generating.config import PRESETS

        self.assertTrue(STORED.exists(), "run `python -m PhyloGuide golden write --path tests/golden.json`")
        stored = json.loads(STORED.read_text(encoding="utf-8"))
        self.assertEqual(sorted(stored), sorted(PRESETS))
        for name, entry in stored.items():
            self.assertEqual(sorted(entry), sorted(GENERATED_FILES + ("digest",)), name)
            for file_name, value in entry.items():
                self.assertEqual(len(value), 64, f"{name}/{file_name}")

    def test_digest_changes_when_a_file_changes(self):
        import shutil
        import uuid

        work = ROOT / "out" / "_golden_tests" / uuid.uuid4().hex
        self.addCleanup(lambda: shutil.rmtree(work.parent, ignore_errors=True))
        work.mkdir(parents=True)
        for name in GENERATED_FILES:
            (work / name).write_text(f"{name}\n", encoding="utf-8")
        before = file_digests(work)
        before_total = dataset_digest(work)
        (work / "tree.nwk").write_text("changed\n", encoding="utf-8")
        after = file_digests(work)
        self.assertNotEqual(before["tree.nwk"], after["tree.nwk"])
        self.assertNotEqual(before_total, dataset_digest(work))
        for name in GENERATED_FILES:
            if name != "tree.nwk":
                self.assertEqual(before[name], after[name], name)

    def test_missing_file_is_reported(self):
        import shutil
        import uuid

        work = ROOT / "out" / "_golden_tests" / uuid.uuid4().hex
        self.addCleanup(lambda: shutil.rmtree(work.parent, ignore_errors=True))
        work.mkdir(parents=True)
        with self.assertRaises(FileNotFoundError):
            dataset_digest(work)

    def test_compare_names_the_changed_file(self):
        def entry(seed: str) -> dict:
            return {name: seed * 64 for name in GENERATED_FILES + ("digest",)}

        expected = {"v0": entry("a"), "v1": entry("b")}
        actual = {"v0": entry("a"), "v1": dict(entry("b"), **{"tree.nwk": "c" * 64})}
        problems = compare(expected, actual)
        self.assertTrue(any("tree.nwk" in item for item in problems), problems)
        self.assertTrue(any(item.startswith("v1") for item in problems), problems)
        self.assertFalse(any(item.startswith("v0") for item in problems), problems)

    def test_subset_write_keeps_other_presets(self):
        import shutil
        import uuid

        work = ROOT / "out" / "_golden_tests" / uuid.uuid4().hex
        self.addCleanup(lambda: shutil.rmtree(work.parent, ignore_errors=True))
        work.mkdir(parents=True)
        target = work / "golden.json"
        target.write_text(json.dumps({"v1": "b" * 64}), encoding="utf-8")
        write_golden(target, ["v0"])
        stored = json.loads(target.read_text(encoding="utf-8"))
        self.assertEqual(stored["v1"], "b" * 64)
        self.assertEqual(sorted(stored["v0"]), sorted(GENERATED_FILES + ("digest",)))

    def test_compare_reports_both_directions(self):
        expected = {"v0": "a" * 64, "v1": "b" * 64}
        actual = {"v0": "a" * 64, "v2": "c" * 64}
        problems = compare(expected, actual)
        self.assertTrue(any("v1" in item for item in problems))
        self.assertTrue(any("v2" in item for item in problems))
        self.assertFalse(any("v0" in item for item in problems))

    def test_generated_data_matches_the_golden_digests(self):
        stored = json.loads(STORED.read_text(encoding="utf-8"))
        actual = build_digests(sorted(stored))
        problems = compare(stored, actual)
        self.assertEqual(problems, [],
                         "generated data changed; if the change is intended run "
                         "`python -m PhyloGuide golden write --path tests/golden.json`")


if __name__ == "__main__":
    unittest.main()
