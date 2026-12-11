"""ゼロコミットメント型 kernel 攻撃の回帰テスト。"""

import unittest

from cmnw24_recovery import binding as B
from cmnw24_recovery.kernel_attack import (
    construct_zero_commitment_openings,
    find_ternary_kernel_vector,
    run_kernel_attack,
)
from cmnw24_recovery.params import Params


P = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestKernelConstruction(unittest.TestCase):
    def setUp(self):
        self.setup = B.random_setup(P, 0)
        self.A = self.setup.A_list()
        self.delta, _ = find_ternary_kernel_vector(P, self.A, seed=12345)

    def test_search_finds_norm_one_kernel(self):
        self.assertIsNotNone(self.delta)
        self.assertEqual(len(self.delta), P.dims()["A"][1])
        self.assertLessEqual(max(abs(x) for x in self.delta), P.beta0)
        self.assertEqual(sum(self.A[0][i] * self.delta[i] for i in range(len(self.delta))) % P.q, 0)

    def test_construction_passes_judge(self):
        op0, op1 = construct_zero_commitment_openings(P, self.A, self.delta)
        judged = B.judge_binding(P, self.setup, [0], op0, op1, checker="dense")
        self.assertTrue(judged["binding_broken"])
        self.assertEqual(judged["open_check"], [True, True])
        self.assertEqual([x["ok"] for x in judged["independent_check"]], [True, True])
        self.assertTrue(judged["sis"]["ok"])
        self.assertEqual(judged["sis"]["delta_norm"], 1)

    def test_construction_rejects_unsuitable_delta(self):
        m = P.dims()["A"][1]
        for delta in ([0] * m, [1] + [0] * (m - 1), [2] + [0] * (m - 1), [0] * (m - 1)):
            with self.subTest(delta=delta):
                with self.assertRaises(ValueError):
                    construct_zero_commitment_openings(P, self.A, delta)

    def test_search_is_n_one_only(self):
        p = Params(q=7, n=2, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        A = B.random_setup(p, 0).A_list()
        with self.assertRaises(ValueError):
            find_ternary_kernel_vector(p, A, seed=0)


class TestKernelRun(unittest.TestCase):
    def test_run_reports_break_and_evaluation(self):
        result = run_kernel_attack(P, setup_seed=0, search_seed=12345, backend="python",
                                   checker="dense")
        self.assertTrue(result["found"])
        self.assertEqual(result["search"]["backend"], "python")
        self.assertTrue(result["judge"]["binding_broken"])
        self.assertEqual(result["judge"]["open_check"], [True, True])
        self.assertTrue(result["sis"]["ok"])
        self.assertEqual(result["claim"]["delta_norm"], 1)
        self.assertEqual(result["evaluation"]["accepted"], [True, True])
        self.assertTrue(result["evaluation"]["u"][0] != result["evaluation"]["u"][1])


if __name__ == "__main__":
    unittest.main()
