import unittest

from cmnw24_recovery.mno26_runtime_audit import (
    _alpha_for_q_bits,
    audit_row,
    preset_params,
    proof_bits_at_q_bits,
    run_runtime_audit,
)


class MNO26RuntimeAuditTests(unittest.TestCase):
    def test_toy_row_has_positive_sizes_and_ops(self):
        p = preset_params()["toy_r2_k1_l2"]
        row = audit_row("toy_r2_k1_l2", p)
        self.assertEqual(row["params"]["L"], 8)
        self.assertGreater(row["sizes"]["proof_bits"], 0)
        self.assertGreater(row["ops"]["commit_ops"], 0)
        self.assertGreater(row["ops"]["session_ops"], 0)
        self.assertGreater(row["ops"]["verifier_ops"], 0)
        self.assertTrue(row["beta"]["q_bits_ge_beta_y_ell"])
        self.assertFalse(row["beta"]["q_bits_ge_beta_star_estimate"])

    def test_proof_bits_grow_with_q_bits(self):
        p = preset_params()["toy_r2_k1_l2"]
        small = proof_bits_at_q_bits(p, 20)
        large = proof_bits_at_q_bits(p, 40)
        self.assertGreater(large, small)
        self.assertEqual(_alpha_for_q_bits(p, 20), 20)
        self.assertEqual(_alpha_for_q_bits(p, 40), 40)

    def test_beta_star_scenario_is_labeled_hypothetical(self):
        p = preset_params()["toy_r2_k1_l2"]
        row = audit_row("toy_r2_k1_l2", p)
        scenario = row["if_q_bits_near_beta_star"]
        self.assertGreater(scenario["q_bits"], row["params"]["q_bits"])
        self.assertGreater(scenario["proof_inflation_factor"], 1.0)
        self.assertIn("仮想", scenario["note"])

    def test_measurement_smoke_accepts_session(self):
        result = run_runtime_audit(("toy_r2_k1_l2",), measure=True)
        measured = result["measurements"]["toy_r2_k1_l2"]
        self.assertTrue(measured["verified"], measured["verify_reason"])
        self.assertGreaterEqual(measured["commit_seconds"], 0.0)
        self.assertGreaterEqual(measured["session_seconds"], 0.0)


if __name__ == "__main__":
    unittest.main()
