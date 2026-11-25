"""The self check's evidence bar must behave sensibly."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from Project13_generating.refscan.stats import Z_BAR, two_proportion_z


class TwoProportionZTests(unittest.TestCase):
    def test_known_numbers_from_v0(self):
        """13/35 positives in a block vs 3/83 in neutral sequence -> z = +4.86."""
        self.assertAlmostEqual(two_proportion_z(13, 35, 3, 83), 4.86, places=1)

    def test_equal_rates_are_zero(self):
        self.assertEqual(two_proportion_z(5, 10, 50, 100), 0.0)

    def test_direction_is_signed(self):
        self.assertLess(two_proportion_z(3, 83, 13, 35), 0.0)
        self.assertGreater(two_proportion_z(13, 35, 3, 83), 0.0)

    def test_more_data_gives_more_evidence(self):
        small = two_proportion_z(6, 10, 2, 10)
        large = two_proportion_z(600, 1000, 200, 1000)
        self.assertGreater(large, small)

    def test_empty_group_is_zero_not_a_crash(self):
        self.assertEqual(two_proportion_z(5, 0, 3, 10), 0.0)
        self.assertEqual(two_proportion_z(0, 10, 0, 10), 0.0)

    def test_bar_is_the_usual_95_percent_one_sided_value(self):
        self.assertAlmostEqual(Z_BAR, 1.645)

    def test_a_borderline_case_needs_both_direction_and_size(self):
        # 12/40 (0.30) vs 4/40 (0.10): clearly directional, z just under 2.2
        z = two_proportion_z(12, 40, 4, 40)
        self.assertGreater(z, Z_BAR)
        # 5/40 (0.125) vs 3/40 (0.075): the same shape but too small to assert
        self.assertLess(two_proportion_z(5, 40, 3, 40), Z_BAR)


if __name__ == "__main__":
    unittest.main()
