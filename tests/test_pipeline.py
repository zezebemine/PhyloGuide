"""End-to-end: generate twice, labels recompute, scenarios bite."""

import csv
import hashlib
import json
import shutil
import sys
import unittest
import uuid
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Project13_generating.refscan.cli import main as refscan_main  # noqa: E402
from Project13_generating.cli import main as gen_main  # noqa: E402

WORK = ROOT / "out" / "_tests"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.workdir = WORK / uuid.uuid4().hex
        self.workdir.mkdir(parents=True, exist_ok=True)
        self.addCleanup(lambda: shutil.rmtree(self.workdir.parent, ignore_errors=True))

    def _generate(self, directory: Path) -> None:
        gen_main(["generate", "--out", str(directory), "--seed", "13"])
        refscan_main(["scan", "--data", str(directory)])
        refscan_main(["label", "--data", str(directory)])

    def test_determinism_and_checks(self):
        first = self.workdir / "a"
        second = self.workdir / "b"
        self._generate(first)
        self._generate(second)
        for name in ("sequences.fasta", "tree.nwk", "refs.tsv", "sites.tsv", "hits.tsv"):
            self.assertEqual(digest(first / name), digest(second / name), name)
        for scope in ("wanted", "wanted_near", "single"):
            self.assertEqual(digest(first / scope / "truth.tsv"),
                             digest(second / scope / "truth.tsv"), scope)
        self.assertEqual(refscan_main(["check", "--data", str(first)]), 0)

    def test_scenarios_leave_evidence(self):
        data = self.workdir / "v0"
        self._generate(data)
        scenarios = json.loads((data / "scenarios.json").read_text(encoding="utf-8"))["items"]
        self.assertTrue(scenarios, "expected similar-copy scenarios")
        for item in scenarios:
            self.assertNotIn("positive", item)
            self.assertNotIn("label", item)
        with (data / "wanted" / "truth.tsv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(any(int(r["n_other_gene_d0"]) > 0 for r in rows),
                        "similar copies should produce other-gene hits")


if __name__ == "__main__":
    unittest.main()
