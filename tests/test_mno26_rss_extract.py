"""MNO26 RSS の HNF 右逆元・抽出ノルム toy 監査の回帰テスト。"""

import unittest

from cmnw24_recovery.mno26_rss_extract import (
    _apply_h_kron,
    _det_int,
    hnf_right_inverse,
    run_rss_audit,
)
from cmnw24_recovery.params import Params


class TestHnfRightInverse(unittest.TestCase):
    def test_known_right_inverse(self):
        a = [[1, 0, 0], [0, 1, 0]]
        b = hnf_right_inverse(a)
        self.assertIsNotNone(b)
        self.assertEqual(len(b), 3)
        self.assertEqual(len(b[0]), 2)
        self.assertEqual([[row[0] for row in b], [row[1] for row in b]],
                         [[1, 0, 0], [0, 1, 0]])

    def test_random_binary_matrix(self):
        import random
        rng = random.Random(0)
        a = [[rng.randrange(2) for _ in range(10)] for _ in range(2)]
        b = hnf_right_inverse(a)
        self.assertIsNotNone(b)
        prod = [[sum(a[i][k] * b[k][j] for k in range(len(b)))
                 for j in range(len(b[0]))] for i in range(len(a))]
        self.assertEqual(prod, [[1, 0], [0, 1]])

    def test_singular_matrix_is_rejected(self):
        self.assertIsNone(hnf_right_inverse([[1, 0], [1, 0]]))

    def test_determinant(self):
        self.assertEqual(_det_int([[1, 2], [3, 4]]), -2)
        self.assertEqual(_det_int([[2]]), 2)


class TestExtractionFormula(unittest.TestCase):
    def test_h_kron_unit_columns(self):
        p = Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        h = [[0] * 2 for _ in range(5 * p.r)]
        h[0] = [1, 0]
        h[1] = [0, 1]
        base = p.r ** 1 * p.n * p.alpha
        inputs = [[i] * base for i in range(5 * p.r)]
        out = _apply_h_kron(h, inputs, p, 1)
        self.assertEqual(out, inputs[0] + inputs[1])

    def test_audit_smoke(self):
        p = Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
        result = run_rss_audit(p, hnf_trials=2, extract_trials=2, seed=7)
        self.assertEqual(result["hnf"]["trials"], 2)
        self.assertEqual(len(result["extraction"]["max_norm_by_layer"]), p.ell)
        self.assertTrue(all(x > 0 for x in result["extraction"]["max_norm_by_layer"]))
        self.assertEqual(len(result["beta_star"]["heuristic_log2_by_layer"]), p.ell)
        self.assertTrue(all(x is not None
                            for x in result["beta_star"]["actual_log2_by_layer"]))


if __name__ == "__main__":
    unittest.main()
