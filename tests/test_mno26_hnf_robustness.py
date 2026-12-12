"""MNO26 HNF 右逆元 survey の回帰テスト。"""

import unittest

from cmnw24_recovery.mno26_hnf_robustness import run_survey, survey_n
from cmnw24_recovery.mno26_rss_extract import hnf_right_inverse


class TestHnfRobustness(unittest.TestCase):
    def test_small_survey(self):
        row = survey_n(2, trials=3, seed=1)
        self.assertEqual(row["trials"], 3)
        self.assertEqual(row["successes"], 3)
        self.assertEqual(row["failures"], 0)
        self.assertEqual(row["m"], 10)
        self.assertEqual(row["max_bit_length"], 1)
        self.assertLess(row["actual_log2_max"], row["lemma13_log2_naive"])
        self.assertEqual(len(row["per_trial"]), 3)

    def test_survey_shape(self):
        result = run_survey((2, 4), trials=2, seed=2)
        self.assertEqual(len(result["rows"]), 2)
        self.assertEqual([row["n"] for row in result["rows"]], [2, 4])
        self.assertTrue(all(row["success_rate"] == 1.0 for row in result["rows"]))

    def test_non_unit_pivot_has_no_right_inverse(self):
        self.assertIsNone(hnf_right_inverse([[2, 0], [0, 1]]))
        self.assertIsNone(hnf_right_inverse([[2, 0, 0], [0, 1, 0]]))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            survey_n(0)
        with self.assertRaises(ValueError):
            survey_n(2, trials=0)


if __name__ == "__main__":
    unittest.main()
