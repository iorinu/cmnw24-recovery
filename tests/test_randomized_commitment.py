"""G^{-1}_rand に置き換えた randomized commitment の toy 監査テスト。"""

import random
import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.kron import apply_I_kron_M, gadget
from cmnw24_recovery.params import Params
from cmnw24_recovery.randomized_commitment import (
    BlockGaussianSampler,
    deterministic_commitment_tv,
    exact_commitment_tv,
    exact_t_distribution,
    randomized_commit,
    randomized_open_check,
    run_audit,
    transcript_recovery_audit,
)


def toy_params():
    return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


def toy31_params():
    return Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)


class TestRandomizedCommitment(unittest.TestCase):
    def setUp(self):
        self.p = toy_params()
        self.A = random_setup(self.p, 0).A_list()
        self.f0 = [0] * self.p.L
        self.f1 = [0] * self.p.L
        self.f1[0] = 1

    def test_g_inv_rand_satisfies_gadget_relation(self):
        sampler = BlockGaussianSampler(self.p, 2.0)
        rng = random.Random(1)
        u = [0, 1, 3, 6, 2, 5]
        y = sampler.g_inv_rand(u, rng)
        self.assertEqual(len(y), len(u) * self.p.alpha)
        self.assertTrue(all(isinstance(x, int) for x in y))
        self.assertEqual(
            gadget(y, self.p.n, self.p.alpha, self.p.delta, self.p.q,
                   self.p.gadget_layout),
            [x % self.p.q for x in u],
        )

    def test_g_inv_rand_works_for_n_greater_than_one(self):
        p = Params(q=7, n=2, r=2, kappa=1, tau=1, ell=1, delta=2, beta=1)
        sampler = BlockGaussianSampler(p, 2.0)
        rng = random.Random(2)
        u = [1, 4, 0, 6]
        y = sampler.g_inv_rand(u, rng)
        self.assertEqual(len(y), len(u) * p.alpha)
        self.assertEqual(
            gadget(y, p.n, p.alpha, p.delta, p.q, p.gadget_layout),
            [x % p.q for x in u],
        )

    def test_block_conditioning_matches_gadget_congruence(self):
        p = self.p
        sampler = BlockGaussianSampler(p, 2.0)
        pw = [pow(p.delta, a, p.q) for a in range(p.alpha)]
        for u in range(p.q):
            residues_list, cum_list = sampler.by_u[u]
            self.assertAlmostEqual(cum_list[-1], 1.0)
            for residues in residues_list:
                got = sum(pw[a] * residues[a] for a in range(p.alpha)) % p.q
                self.assertEqual(got, u)

    def test_randomized_commit_relations_for_both_modes(self):
        f = [1, 2, 3, 4, 5, 6, 0, 1]
        for mode in ("all", "top_only"):
            t, s = randomized_commit(
                self.p, self.A, f, 2.0, random.Random(7), mode=mode)
            self.assertEqual(len(s), self.p.ell + 1)
            for j, layer in enumerate(s):
                self.assertEqual(len(layer), self.p.s_len(j))
            self.assertTrue(randomized_open_check(self.p, self.A, t, f, s))
            self.assertEqual(
                t, apply_I_kron_M(self.A, s[0], self.p.q))

    def test_deterministic_commitment_is_distinguishable(self):
        tv, info = deterministic_commitment_tv(
            self.p, self.A, self.f0, self.f1)
        self.assertEqual(tv, 1.0)
        self.assertNotEqual(info["t0"], info["t1"])

    def test_exact_hiding_tv_depends_on_sigma(self):
        tv_small, _ = exact_commitment_tv(
            self.p, self.A, self.f0, self.f1, 1.0, mode="all")
        tv_mid, _ = exact_commitment_tv(
            self.p, self.A, self.f0, self.f1, 2.0, mode="all")
        tv_large, _ = exact_commitment_tv(
            self.p, self.A, self.f0, self.f1, 3.0, mode="all")
        self.assertGreater(tv_small, 0.9)
        self.assertLess(tv_mid, tv_small)
        self.assertGreater(tv_mid, 0.0)
        self.assertLess(tv_large, 1e-4)

    def test_all_layer_randomization_hides_better_than_top_only(self):
        tv_all, _ = exact_commitment_tv(
            self.p, self.A, self.f0, self.f1, 3.0, mode="all")
        tv_top, _ = exact_commitment_tv(
            self.p, self.A, self.f0, self.f1, 3.0, mode="top_only")
        self.assertGreater(tv_top, tv_all)
        self.assertGreater(tv_top, 1e-4)

    def test_exact_t_distribution_is_normalized(self):
        marginals = exact_t_distribution(
            self.p, self.A, self.f1, 2.0, mode="all")
        self.assertEqual(len(marginals), 1)
        self.assertAlmostEqual(sum(marginals[0]), 1.0, places=12)
        self.assertTrue(all(x >= 0.0 for x in marginals[0]))

    def test_q31_hiding_becomes_tiny_at_sigma_1_5_delta(self):
        p = toy31_params()
        A = random_setup(p, 0).A_list()
        f0 = [0] * p.L
        f1 = [0] * p.L
        f1[0] = 1
        tv_small, _ = exact_commitment_tv(p, A, f0, f1, 2.0, mode="all")
        tv_large, _ = exact_commitment_tv(p, A, f0, f1, 6.0, mode="all")
        self.assertGreater(tv_small, 0.5)
        self.assertLess(tv_large, 1e-8)

    def test_transcript_recovery_still_recovers_randomized_witness(self):
        p = toy31_params()
        A = random_setup(p, 0).A_list()
        f = [3, 1, 4, 1, 5, 9, 2, 6]
        audit = transcript_recovery_audit(
            p, A, f, 6.0, mode="all", sessions=20, seed=0, session_seed=1)
        self.assertTrue(audit["algebra_holds"])
        self.assertEqual(audit["accepted"], 20)
        self.assertEqual(audit["recovery"]["status"], "recovered")
        self.assertTrue(audit["truth"]["f_equal"])
        self.assertTrue(all(audit["truth"]["s_equal"]))
        self.assertLess(audit["accepted_under_original_beta"], 20)

    def test_run_audit_reports_scope_and_caveats(self):
        result = run_audit(
            self.p, sigmas=[2.0], modes=("all", "top_only"),
            sessions=32, include_recovery=True)
        self.assertEqual(result["status"], "toy_randomized_commitment_audit")
        self.assertEqual(len(result["results"]), 2)
        self.assertIn("hiding_tv", result["results"][0])
        self.assertIn("recovery_audit", result["results"][0])
        self.assertIn("toy", result["scope"])
        self.assertTrue(any("base protocol" in c for c in result["caveats"]))


if __name__ == "__main__":
    unittest.main()
