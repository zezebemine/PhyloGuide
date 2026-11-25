"""Golden digests: a code change must not silently alter the generated data.

中文说明：出厂指纹测试——代码改动不许悄悄改变生成的数据。
"""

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
)
from Project13_generating.golden import main as golden_main  # noqa: E402

STORED = ROOT / "tests" / "golden.json"


class GoldenDigestTests(unittest.TestCase):
    def test_stored_file_exists_and_lists_every_preset(self):
        """每个预设都要有指纹，且每个生成文件都要单独有一条。

        中文说明：每个预设都要有指纹，且每个生成文件都要单独有一条。
        """
        from Project13_generating.config import PRESETS

        self.assertTrue(STORED.exists(), "run `python -m Project13_generating.golden --write tests/golden.json`")
        stored = json.loads(STORED.read_text(encoding="utf-8"))
        self.assertEqual(sorted(stored), sorted(PRESETS))
        for name, entry in stored.items():
            self.assertEqual(sorted(entry), sorted(GENERATED_FILES + ("digest",)), name)
            for file_name, value in entry.items():
                self.assertEqual(len(value), 64, f"{name}/{file_name}")

    def test_digest_changes_when_a_file_changes(self):
        """单个文件变动 → 该文件的指纹和总指纹都变，其余文件不变。

        中文说明：单个文件变动 → 该文件的指纹和总指纹都变，其余文件不变。
        """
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
        """缺文件必须报错，不能算出一个"看起来正常"的指纹。

        中文说明：缺文件必须报错，不能算出一个"看起来正常"的指纹。
        """
        import shutil
        import uuid

        work = ROOT / "out" / "_golden_tests" / uuid.uuid4().hex
        self.addCleanup(lambda: shutil.rmtree(work.parent, ignore_errors=True))
        work.mkdir(parents=True)
        with self.assertRaises(FileNotFoundError):
            dataset_digest(work)

    def test_compare_names_the_changed_file(self):
        """差异信息要指名到文件，而不只是"数据变了"。

        中文说明：差异信息要指名到文件，而不只是"数据变了"。
        """
        def entry(seed: str) -> dict:
            return {name: seed * 64 for name in GENERATED_FILES + ("digest",)}

        expected = {"v0": entry("a"), "v1": entry("b")}
        actual = {"v0": entry("a"), "v1": dict(entry("b"), **{"tree.nwk": "c" * 64})}
        problems = compare(expected, actual)
        self.assertTrue(any("tree.nwk" in item for item in problems), problems)
        self.assertTrue(any(item.startswith("v1") for item in problems), problems)
        self.assertFalse(any(item.startswith("v0") for item in problems), problems)

    def test_subset_write_keeps_other_presets(self):
        """只刷新一个预设时，不能把其它预设的基线删掉。

        中文说明：只刷新一个预设时，不能把其它预设的基线删掉。
        """
        import shutil
        import uuid

        work = ROOT / "out" / "_golden_tests" / uuid.uuid4().hex
        self.addCleanup(lambda: shutil.rmtree(work.parent, ignore_errors=True))
        work.mkdir(parents=True)
        target = work / "golden.json"
        target.write_text(json.dumps({"v1": "b" * 64}), encoding="utf-8")
        self.assertEqual(golden_main(["--write", str(target), "--presets", "v0"]), 0)
        stored = json.loads(target.read_text(encoding="utf-8"))
        self.assertEqual(stored["v1"], "b" * 64)
        self.assertEqual(sorted(stored["v0"]), sorted(GENERATED_FILES + ("digest",)))

    def test_compare_reports_both_directions(self):
        """多出来的预设、少掉的预设都要报。

        中文说明：多出来的预设、少掉的预设都要报。
        """
        expected = {"v0": "a" * 64, "v1": "b" * 64}
        actual = {"v0": "a" * 64, "v2": "c" * 64}
        problems = compare(expected, actual)
        self.assertTrue(any("v1" in item for item in problems))
        self.assertTrue(any("v2" in item for item in problems))
        self.assertFalse(any("v0" in item for item in problems))

    def test_generated_data_matches_the_golden_digests(self):
        """真正的回归防线：重新生成四个预设，逐文件比对基线。

        中文说明：真正的回归防线——重新生成四个预设，逐文件比对基线。
        """
        stored = json.loads(STORED.read_text(encoding="utf-8"))
        actual = build_digests(sorted(stored))
        problems = compare(stored, actual)
        self.assertEqual(problems, [],
                         "generated data changed; if the change is intended run "
                         "`python -m Project13_generating.golden --write tests/golden.json`")


if __name__ == "__main__":
    unittest.main()
