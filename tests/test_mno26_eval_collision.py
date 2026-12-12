"""同じ評価点・同じ評価値の 2 opening 実験の回帰テスト。"""

import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.kernel_attack import (
    construct_zero_commitment_openings,
    find_ternary_kernel_vector,
)
from cmnw24_recovery.mno26_eval_collision import (
    eval_poly,
    polynomial_coefficients,
    roots_mod_prime,
    run_same_u_attack,
    trim,
)
from cmnw24_recovery.params import Params


P = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestPolynomialRoots(unittest.TestCase):
    def test_roots_of_known_polynomials(self):
        self.assertEqual(roots_mod_prime([6, 0, 1], 7), [1, 6])  # x^2 - 1
        self.assertEqual(roots_mod_prime([0, 6, 0, 1], 7), [0, 1, 6])  # x^3 - x
        self.assertEqual(roots_mod_prime([1, 0, 1], 7), [])  # x^2 + 1 は根なし
        self.assertEqual(roots_mod_prime([3], 7), [])
        self.assertEqual(roots_mod_prime([0, 1], 7), [0])

    def test_zero_polynomial_rejected(self):
        with self.assertRaises(ValueError):
            roots_mod_prime([0, 0], 7)

    def test_eval_and_trim(self):
        self.assertEqual(eval_poly([3, 5], 5, 7), 0)
        self.assertEqual(trim([0, 7, 0, 14], 7), [])


class TestSameUEvaluation(unittest.TestCase):
    def setUp(self):
        self.setup = random_setup(P, 0)
        self.A = self.setup.A_list()
        self.delta, _ = find_ternary_kernel_vector(P, self.A, seed=12345)

    def test_same_u_attack_is_accepted(self):
        result = run_same_u_attack(P, self.delta, checker="dense")
        self.assertTrue(result["found"])
        self.assertEqual(result["status"], "same_u_both_accepted")
        self.assertEqual(result["t"], [0])
        self.assertEqual(result["point"], 5)
        self.assertEqual(result["u"], [[0], [0]])
        self.assertTrue(result["same_u"])
        # q=7 では中間 response がすべて一致する。q=67M の結果では final response が
        # 異なるので、RUR event の判定はそちらで確認する。
        self.assertTrue(result["same_first_message"])
        self.assertTrue(result["same_challenges"])
        self.assertFalse(result["responses_differ"])
        self.assertFalse(result["rur_event"])
        self.assertTrue(result["f_distinct_mod_q"])
        self.assertTrue(result["judge"]["binding_broken"])
        self.assertEqual(result["judge"]["open_check"], [True, True])
        self.assertEqual(result["accepted"], [True, True])
        self.assertEqual(result["challenges_issued"], [2, 2])

    def test_point_not_a_root_is_reported(self):
        result = run_same_u_attack(P, self.delta, point=0, checker="dense")
        self.assertFalse(result["found"])
        self.assertEqual(result["status"], "point_not_a_root")

    def test_polynomial_form_is_scalar_only(self):
        p2 = Params(q=7, n=2, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        with self.assertRaises(ValueError):
            polynomial_coefficients(p2, [0] * p2.L)
        with self.assertRaises(ValueError):
            run_same_u_attack(p2, [1] * p2.dims()["A"][1])

    def test_constructed_openings_use_the_same_t(self):
        op0, op1 = construct_zero_commitment_openings(P, self.A, self.delta)
        self.assertEqual(list(op0.f), [0] * P.L)
        self.assertNotEqual([x % P.q for x in op0.f], [x % P.q for x in op1.f])


if __name__ == "__main__":
    unittest.main()
