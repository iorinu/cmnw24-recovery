"""非 toy 基本方式の sampled MNO26 §1.2 mask 監査のテスト。"""

import unittest

from cmnw24_recovery.params import Params
from cmnw24_recovery.mno26_zk_mask_sampled import (
    leak_diagnostics,
    make_sampler,
    preset_params,
    run_sampled_audit,
    sampled_transcript_checks,
)


class TestMno26ZkMaskSampled(unittest.TestCase):
    def test_tiny_audit_relations_and_leak_direction(self):
        p = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        res = run_sampled_audit(
            p, a_seed=0, message_seed=0, sigma_factors=(1.0,),
            sessions=1, max_norm_factor=10.0, seed=0, include_leak=True)
        self.assertEqual(res["status"], "sampled_mno26_zk_mask_field_audit")
        self.assertTrue(res["all_relation_checks_accepted"])
        row = res["rows"][0]
        self.assertIsNotNone(row["max_norm"])
        for c in (0, 1):
            self.assertTrue(row["transcript_checks"][str(c)]["honest_accepted"])
            self.assertTrue(row["transcript_checks"][str(c)]["simulator_accepted"])
        leak = {x["c"]: x for x in row["leak_diagnostics"]}
        for j in range(p.ell + 1):
            self.assertGreater(
                leak[1]["honest_layer_signed_mean"][j],
                leak[1]["simulator_layer_signed_mean"][j])
        self.assertLessEqual(
            abs(leak[0]["honest_layer_signed_mean"][0]
                - leak[0]["simulator_layer_signed_mean"][0]),
            1.0,
        )

    def test_sampler_constructor_matches_params(self):
        p = Params(q=31, n=2, r=2, kappa=1, tau=1, ell=1, delta=4,
                   beta=1, gadget_layout="block")
        s = make_sampler(p, 4.0)
        self.assertEqual((s.q, s.delta, s.alpha, s.n, s.layout),
                         (31, 4, 3, 2, "block"))

    def test_non_toy_L9_smoke_relations(self):
        p = preset_params("L9-r8-a3")
        self.assertGreater(p.q, 2**59)
        res = run_sampled_audit(
            p, a_seed=0, message_seed=0, sigma_factors=(1.0,),
            sessions=1, seed=0, include_leak=False)
        self.assertTrue(res["all_relation_checks_accepted"])
        row = res["rows"][0]
        self.assertEqual(row["transcript_checks"]["0"]["honest_reason"], "accepted")
        self.assertEqual(row["transcript_checks"]["1"]["simulator_reason"], "accepted")
        self.assertGreater(row["sampler_stats"]["enumeration_calls"], 0)

    def test_helpers_direct(self):
        p = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        sampler = make_sampler(p, 2.0)
        # A と f は再現用に固定する。
        import random
        from cmnw24_recovery.scheme import setup
        A = setup(p, random.Random(0))
        mrng = random.Random(1)
        f = [mrng.randrange(p.q) for _ in range(p.L)]
        checks = sampled_transcript_checks(p, A, f, 2.0, seed=0, sampler=sampler)
        self.assertTrue(checks["0"]["honest_accepted"])
        leak = leak_diagnostics(
            p, A, f, 2.0, c=1, sessions=1, seed=0, sampler=sampler)
        self.assertEqual(len(leak["honest_layer_signed_mean"]), p.ell + 1)


if __name__ == "__main__":
    unittest.main()
