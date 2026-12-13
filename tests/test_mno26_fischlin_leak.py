import unittest

from cmnw24_recovery.mno26_fischlin_leak import (
    preset_params,
    recover_fischlin_witness,
    run_fischlin_leak_audit,
)


class TestFischlinLeak(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = preset_params()["toy_r2_k1_l2"]
        cls.result = run_fischlin_leak_audit(cls.p, t_values=(1, 5, 16), seed=20261213)
        cls.rows = {row["t"]: row for row in cls.result["rows"]}

    def test_s0_is_leaked_with_one_transcript(self):
        row = self.rows[1]
        self.assertEqual(row["recovery"]["status"], "s0_leak_only")
        self.assertEqual(row["recovery"]["recovered_layers"], [0])
        self.assertTrue(row["recovery"]["layers"][0]["public_commitment_check"])
        self.assertTrue(row["truth_check"]["layer_matches"][0]["matches_truth"])
        self.assertFalse(row["recovery"]["public_relation_holds"])

    def test_partial_recovery_can_beat_count_threshold_but_not_full(self):
        row = self.rows[5]
        self.assertEqual(row["recovery"]["status"], "partial_recovery")
        self.assertEqual(row["recovery"]["recovered_layers"], [0, 1])
        self.assertTrue(row["recovery"]["t_ge_required_by_count"])
        self.assertFalse(row["recovery"]["all_layers_recovered"])
        self.assertTrue(row["truth_check"]["all_recovered_layers_match_truth"])

    def test_enough_transcripts_recover_the_full_witness(self):
        row = self.rows[16]
        self.assertEqual(row["recovery"]["status"], "full_witness_recovered")
        self.assertTrue(row["recovery"]["all_layers_recovered"])
        self.assertTrue(row["recovery"]["public_relation_holds"])
        self.assertTrue(row["truth_check"]["full_witness_matches_truth"])

    def test_layer_full_rank_never_exceeds_dimension(self):
        for row in self.rows.values():
            for layer in row["recovery"]["layers"]:
                self.assertLessEqual(layer["rank"], layer["full_rank"])
                self.assertEqual(layer["full_rank"], layer["rank"] + layer["nullity"])

    def test_recovery_does_not_need_truth_before_the_runner_check(self):
        p = preset_params()["toy_r2_k1_l2"]
        result = run_fischlin_leak_audit(p, t_values=(16,), seed=20261213,
                                         check_truth=False)
        row = result["rows"][0]
        self.assertEqual(row["recovery"]["status"], "full_witness_recovered")
        self.assertIsNone(row["truth_check"])


if __name__ == "__main__":
    unittest.main()
