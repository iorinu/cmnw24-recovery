"""環方式の非 toy sampled MNO26 §1.2 mask 監査のテスト。"""

import unittest

from cmnw24_ring.mno26_zk_mask_sampled import (
    make_ring_sampler,
    preset_params,
    run_ring_sampled_audit,
)


class TestRingMno26ZkMaskSampled(unittest.TestCase):
    def test_tiny_d4_audit_relations_and_leak_direction(self):
        p = preset_params("tiny-d4")
        res = run_ring_sampled_audit(
            p, a_seed=0, message_seed=0, sigma_factors=(1.0,),
            sessions=1, max_norm_factor=10.0, seed=0, include_leak=True,
            leak_c_values=(1,))
        self.assertEqual(res["status"], "sampled_mno26_zk_mask_ring_audit")
        self.assertTrue(res["all_relation_checks_accepted"])
        row = res["rows"][0]
        self.assertIsNotNone(row["max_norm"])
        for c in ("0", "1"):
            self.assertTrue(row["transcript_checks"][c]["honest_accepted"])
            self.assertTrue(row["transcript_checks"][c]["simulator_accepted"])
        leak = row["leak_diagnostics"][0]
        self.assertEqual(leak["c"], 1)
        self.assertEqual(leak["layer_order"], ["z1", "z2"])
        for j in range(2):
            self.assertGreater(
                leak["honest_layer_signed_mean"][j],
                leak["simulator_layer_signed_mean"][j])
        self.assertGreater(row["sampler_stats"]["enumeration_calls"], 0)

    def test_tiny_d8_n2_smoke(self):
        p = preset_params("tiny-d8-n2")
        res = run_ring_sampled_audit(
            p, a_seed=1, message_seed=2, sigma_factors=(1.0,),
            sessions=1, seed=0, include_leak=False)
        self.assertTrue(res["all_relation_checks_accepted"])
        self.assertEqual(res["params"]["n"], 2)

    def test_sampler_constructor_matches_params(self):
        p = preset_params("tiny-d4")
        s = make_ring_sampler(p, float(p.delta))
        self.assertEqual((s.q, s.delta, s.alpha, s.n, s.layout),
                         (p.q, p.delta, p.alpha, 1, "block"))


if __name__ == "__main__":
    unittest.main()
