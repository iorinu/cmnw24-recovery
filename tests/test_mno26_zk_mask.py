"""MNO26 §1.2 mask chain の toy 監査テスト。"""

import random
import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.kron import apply_I_kron_M, gadget
from cmnw24_recovery.mno26_zk_mask import (
    BlockGaussianSampler,
    exact_top_block_shift_tv,
    honest_masked_transcript,
    mask_chain_log_density,
    masked_openings,
    masked_transcript_checks,
    run_audit,
    sample_mask_chain,
    simulate_masked_transcript,
    transcript_tv_audit,
    verify_masked_opening,
)
from cmnw24_recovery.params import Params
from cmnw24_recovery.scheme import commit


def toy31_params():
    return Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)


class TestMno26ZkMask(unittest.TestCase):
    def setUp(self):
        self.p = toy31_params()
        self.A = random_setup(self.p, 0).A_list()
        self.f = [3, 1, 4, 1, 5, 9, 2, 6]
        self.t, self.s = commit(self.p, self.A, self.f)

    def test_mask_chain_relations_and_h_identity(self):
        p, A = self.p, self.A
        chain = sample_mask_chain(p, A, 4.0, random.Random(1))
        h, y, w = chain["h"], chain["y"], chain["w"]
        self.assertEqual(len(y), p.ell + 1)
        self.assertEqual(gadget(y[p.ell], p.n, p.alpha, p.delta, p.q,
                               p.gadget_layout), h)
        for j in range(p.ell):
            self.assertEqual(
                gadget(y[j], p.n, p.alpha, p.delta, p.q, p.gadget_layout),
                apply_I_kron_M(A, y[j + 1], p.q),
            )
        self.assertEqual(w, apply_I_kron_M(A, y[0], p.q))
        z = masked_openings(p, A, self.s, 1, y)
        gz_top = gadget(z[p.ell], p.n, p.alpha, p.delta, p.q, p.gadget_layout)
        self.assertEqual(gz_top, [(h[i] + self.f[i]) % p.q for i in range(len(h))])

    def test_masked_opening_verify_for_both_bits(self):
        p, A = self.p, self.A
        for c in (0, 1):
            tr = honest_masked_transcript(
                p, A, self.t, self.s, 4.0, c, random.Random(10 + c))
            ok, reason = verify_masked_opening(p, A, self.t, tr["w"], c, tr["z"])
            self.assertTrue(ok, reason)
            bad = [list(layer) for layer in tr["z"]]
            bad[0][0] += 1
            ok_bad, _ = verify_masked_opening(p, A, self.t, tr["w"], c, bad)
            self.assertFalse(ok_bad)

    def test_simulator_produces_valid_transcript_without_witness(self):
        p, A = self.p, self.A
        for c in (0, 1):
            tr = simulate_masked_transcript(p, A, self.t, 4.0, c, random.Random(20 + c))
            self.assertEqual(set(tr), {"w", "c", "z", "attempts"})
            ok, reason = verify_masked_opening(p, A, self.t, tr["w"], c, tr["z"])
            self.assertTrue(ok, reason)

    def test_norm_bound_and_invalid_challenge(self):
        p, A = self.p, self.A
        tr = honest_masked_transcript(
            p, A, self.t, self.s, 4.0, 1, random.Random(3))
        norm = max(abs(x) for layer in tr["z"] for x in layer)
        self.assertGreater(norm, 0)
        ok, _ = verify_masked_opening(
            p, A, self.t, tr["w"], 1, tr["z"], max_norm=norm)
        self.assertTrue(ok)
        ok_low, reason = verify_masked_opening(
            p, A, self.t, tr["w"], 1, tr["z"], max_norm=norm - 1)
        self.assertFalse(ok_low)
        self.assertIn("norm", reason)
        with self.assertRaises(ValueError):
            masked_openings(p, A, self.s, 2, tr["z"])
        with self.assertRaises(ValueError):
            verify_masked_opening(p, A, self.t, tr["w"], 1, tr["z"], max_norm=-1)

    def test_log_density_and_shift_score(self):
        p, A = self.p, self.A
        sampler = BlockGaussianSampler(p, 4.0)
        chain = sample_mask_chain(p, A, 4.0, random.Random(7), sampler=sampler)
        y = chain["y"]
        z = masked_openings(p, A, self.s, 1, y)
        log_y = mask_chain_log_density(p, sampler, y)
        log_z = mask_chain_log_density(p, sampler, z)
        self.assertTrue(abs(log_y) < 1e12)
        self.assertTrue(abs(log_z) < 1e12)
        z0 = masked_openings(p, A, self.s, 0, y)
        self.assertEqual(
            mask_chain_log_density(p, sampler, z0),
            mask_chain_log_density(p, sampler, y),
        )

    def test_transcript_tv_audit_zero_control_and_shift_leak(self):
        p, A = self.p, self.A
        c0 = transcript_tv_audit(
            p, A, self.f, 4.0, c=0, samples_train=20, samples_test=30, seed=0)
        self.assertEqual(c0["tv_estimate"], 0.0)
        self.assertEqual(c0["honest_attempts"], 50)
        c1 = transcript_tv_audit(
            p, A, self.f, 4.0, c=1, samples_train=20, samples_test=30, seed=0)
        self.assertGreater(c1["tv_estimate"], 0.0)
        for key in ("threshold", "test_tpr", "test_fpr",
                    "standard_error_approx", "honest_acceptance_rate"):
            self.assertIn(key, c1)

    def test_transcript_tv_audit_with_norm_bound(self):
        p, A = self.p, self.A
        res = transcript_tv_audit(
            p, A, self.f, 4.0, c=1, max_norm=4,
            samples_train=20, samples_test=30, seed=0, max_attempts=50000)
        self.assertEqual(res["max_norm"], 4)
        self.assertGreaterEqual(res["honest_attempts"], 50)
        self.assertGreaterEqual(res["target_attempts"], 50)
        self.assertGreaterEqual(res["tv_estimate_clamped"], 0.0)
        self.assertLessEqual(res["tv_estimate_clamped"], 1.0)

    def test_exact_top_block_tv_zero_and_nonzero_message(self):
        p, A = self.p, self.A
        zero = [0] * p.L
        res0 = exact_top_block_shift_tv(
            p, A, zero, 4.0, block_index=0, bound_factor=3.0)
        self.assertEqual(res0["vector"], [0] * p.alpha)
        self.assertEqual(res0["tv_box_conditioned"], 0.0)
        nonzero = [0] * p.L
        nonzero[0] = 1
        res1 = exact_top_block_shift_tv(
            p, A, nonzero, 4.0, block_index=0, bound_factor=3.0)
        self.assertNotEqual(res1["vector"], [0] * p.alpha)
        self.assertGreater(res1["tv_box_conditioned"], 0.0)
        self.assertGreater(res1["target_box_mass"], 0.999)
        self.assertGreater(res1["shifted_box_mass"], 0.999)
        with self.assertRaises(ValueError):
            exact_top_block_shift_tv(p, A, self.f, 4.0, block_index=99)
        with self.assertRaises(ValueError):
            exact_top_block_shift_tv(p, A, self.f, 4.0, bound_factor=0.0)

    def test_masked_transcript_checks_and_run_audit(self):
        p, A = self.p, self.A
        checks = masked_transcript_checks(p, A, self.f, 4.0, seed=0)
        for c in ("0", "1"):
            self.assertTrue(checks[c]["honest_accepted"])
            self.assertTrue(checks[c]["simulator_accepted"])
        result = run_audit(
            p, sigmas=[4.0], c_values=(0, 1),
            samples_train=20, samples_test=30, seed=0,
            include_full_chain=True,
        )
        self.assertEqual(result["status"], "toy_mno26_zk_mask_audit")
        self.assertEqual(len(result["rows"]), 1)
        row = result["rows"][0]
        self.assertIn("transcript_checks", row)
        self.assertIn("exact_top_block_tv", row)
        self.assertEqual(len(row["full_chain_tv_audits"]), 2)
        self.assertTrue(any("[BTT22]" in c for c in result["caveats"]))


if __name__ == "__main__":
    unittest.main()
