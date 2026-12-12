"""非ゼロ t に対する短い Δ 衝突（A2b）の回帰テスト。"""

import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.kernel_attack import find_ternary_kernel_vector
from cmnw24_recovery.mno26_nonzero_collision import (
    add_top_delta,
    run_nonzero_commitment_attack,
)
from cmnw24_recovery.params import Params


P = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestNonzeroCommitmentCollision(unittest.TestCase):
    def setUp(self):
        self.setup = random_setup(P, 0)
        self.A = self.setup.A_list()
        self.delta, _ = find_ternary_kernel_vector(P, self.A, seed=12345)

    def test_crafted_nonzero_t_is_accepted(self):
        result = run_nonzero_commitment_attack(
            P, self.delta, setup_seed=0, witness_seed=7, random_attempts=2,
            checker="dense")
        self.assertEqual(result["status"], "nonzero_t_same_u_both_accepted")
        self.assertTrue(result["found"])
        crafted = result["crafted"]
        self.assertTrue(crafted["t_nonzero"])
        self.assertEqual(crafted["support_overlap"], 0)
        self.assertLessEqual(crafted["top_norm_after"], P.beta0)
        self.assertTrue(crafted["f_distinct_mod_q"])
        self.assertTrue(crafted["same_u"])
        self.assertEqual(crafted["u0"], crafted["u1"])
        self.assertIn(crafted["point"], crafted["same_u_roots"])
        self.assertEqual(crafted["judge"]["open_check"], [True, True])
        self.assertTrue(crafted["judge"]["binding_broken"])
        self.assertEqual(crafted["judge"]["reason"], "distinct_f_both_open")

    def test_random_honest_attempts_are_recorded(self):
        result = run_nonzero_commitment_attack(
            P, self.delta, setup_seed=0, witness_seed=7, random_attempts=2,
            checker="dense")
        random_honest = result["random_honest"]
        self.assertEqual(random_honest["attempts"], 2)
        self.assertEqual(len(random_honest["results"]), 2)
        for item in random_honest["results"]:
            self.assertIn("top_norm_after", item)
            self.assertIn("support_overlap", item)
            self.assertIn("opening_valid", item)

    def test_add_top_delta_keeps_t(self):
        f = [0] * P.L
        t, op0, op1, before, after, overlap = add_top_delta(P, self.A, f, self.delta)
        self.assertEqual(t, [0])
        self.assertEqual(tuple(op0.s[P.ell][:len(self.delta)]),
                         (0,) * len(self.delta))
        self.assertNotEqual([x % P.q for x in op0.f],
                            [x % P.q for x in op1.f])
        self.assertEqual(overlap, 0)
        self.assertEqual(before, 0)
        self.assertEqual(after, 1)


if __name__ == "__main__":
    unittest.main()
