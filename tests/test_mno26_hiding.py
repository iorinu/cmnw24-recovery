import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.mno26_hiding import (
    commitment_hiding_game,
    determinism_audit,
    find_distinguishing_pair,
    first_message_leak,
    run_hiding_audit,
)
from cmnw24_recovery.params import Params


def toy_params():
    return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestMno26Hiding(unittest.TestCase):
    def setUp(self):
        self.p = toy_params()
        self.setup = random_setup(self.p, 0)
        self.A = self.setup.A_list()

    def test_deterministic_commitment_is_distinguishable(self):
        pair = find_distinguishing_pair(self.p, self.A)
        self.assertIsNotNone(pair)
        self.assertNotEqual(pair["t0"], pair["t1"])
        game = commitment_hiding_game(self.p, self.A, pair)
        self.assertTrue(game["distinguishing"])
        self.assertEqual(game["wins"], 2)
        self.assertEqual(game["advantage"], 1.0)

    def test_determinism_audit_proves_hiding_impossibility(self):
        audit = determinism_audit(self.p, self.A, max_candidates=4)
        self.assertTrue(audit["commit_repeatable"])
        self.assertTrue(audit["distinguishing_pair_found"])
        self.assertGreaterEqual(audit["distinct_commitments"], 2)

    def test_equal_commitments_give_no_advantage(self):
        pair = {"t0": [0], "t1": [0]}
        game = commitment_hiding_game(self.p, self.A, pair)
        self.assertFalse(game["distinguishing"])
        self.assertEqual(game["wins"], 1)
        self.assertEqual(game["advantage"], 0.0)

    def test_first_message_reveals_s0(self):
        leak = first_message_leak(self.p, self.A, [0, 0, 0, 1, 0, 0, 0, 0])
        self.assertTrue(leak["y0_equals_s0"])
        self.assertIsNotNone(leak["recovered_s0"])
        self.assertTrue(leak["accepted"])

    def test_audit_reports_scope_and_caveats(self):
        result = run_hiding_audit(self.p)
        self.assertEqual(result["status"], "commitment_distinguished")
        self.assertTrue(result["commitment"]["game"]["distinguishing"])
        self.assertTrue(result["first_message"]["y0_equals_s0"])
        self.assertIn("full version", " ".join(result["caveats"]))
        self.assertFalse(result["commitment"]["randomized"])
        self.assertTrue(result["hiding_impossible_if_deterministic"])
        self.assertTrue(result["commitment"]["determinism"]["commit_repeatable"])

if __name__ == "__main__":
    unittest.main()
