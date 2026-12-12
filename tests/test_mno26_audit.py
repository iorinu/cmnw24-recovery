"""MNO26 の β_l* / Minkowski 監査の回帰テスト。"""

import json
import math
import unittest

from cmnw24_recovery.mno26_audit import (
    audit_row,
    beta_star_log2_estimate,
    hnf_log2_estimate,
    minkowski_log2_l1_exact,
    minkowski_log2_l1_paper,
    run_audit,
    sensitivity_row,
)
from cmnw24_recovery.params import Params


P = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestAuditEstimates(unittest.TestCase):
    def test_minkowski_formula(self):
        m = P.dims()["A"][1]
        expected = 0.5 * math.log2(m) + (P.n * math.log2(P.q)) / m
        self.assertAlmostEqual(minkowski_log2_l1_exact(P), expected, places=12)
        self.assertLessEqual(minkowski_log2_l1_exact(P), minkowski_log2_l1_paper(P) + 1e-12)

    def test_hnf_and_beta_star_are_monotone(self):
        p_more_rounds = Params(q=7, n=1, r=2, kappa=1, tau=1, ell=3, delta=2, beta=1)
        p_bigger_r = Params(q=7, n=1, r=4, kappa=1, tau=1, ell=2, delta=2, beta=1)
        p_bigger_kappa = Params(q=7, n=1, r=2, kappa=2, tau=1, ell=2, delta=2, beta=1)
        self.assertGreater(beta_star_log2_estimate(p_more_rounds), beta_star_log2_estimate(P))
        self.assertGreater(beta_star_log2_estimate(p_bigger_r), beta_star_log2_estimate(P))
        self.assertGreater(beta_star_log2_estimate(p_bigger_kappa), beta_star_log2_estimate(P))
        self.assertGreater(hnf_log2_estimate(p_bigger_kappa, 1.0), hnf_log2_estimate(P, 1.0))

    def test_hnf_constant_scales_estimate(self):
        self.assertAlmostEqual(hnf_log2_estimate(P, 2.0), 2.0 * hnf_log2_estimate(P, 1.0), places=9)
        with self.assertRaises(ValueError):
            hnf_log2_estimate(P, -1.0)

    def test_row_flags_and_json(self):
        row = audit_row("toy", P)
        self.assertTrue(row["q_le_beta_star"])
        self.assertTrue(row["q_e_i_in_relaxed_relation"])
        self.assertTrue(row["q_e_i_gadget_zero"])
        self.assertFalse(row["q_e_i_is_binding_collision"])
        self.assertIn("log2_minkowski_l1_exact", row)
        json.dumps(row)
        result = run_audit({"toy": P})
        self.assertIn("rows", result)
        self.assertIn("caveats", result)
        json.dumps(result)
        sens = sensitivity_row("toy", P)
        self.assertIn("1.0", sens["log2_beta_star_by_hnf_constant"])


if __name__ == "__main__":
    unittest.main()
