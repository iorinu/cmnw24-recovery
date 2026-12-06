"""環方式（Appendix A）の opening 検査と評価 binding 観測のテスト。"""

import random
import unittest

from cmnw24_ring import binding as B
from cmnw24_ring.params import tiny_presets
from cmnw24_ring.scheme import commit, make_instance


def params():
    return list(tiny_presets().values())


def zero_A(p, cols_ring):
    return [[[0] * p.d for _ in range(cols_ring)] for _ in range(p.n)]


class TestRingOpenCheck(unittest.TestCase):
    def test_honest_commit_is_accepted_and_tampering_is_rejected(self):
        for p in params():
            with self.subTest(p=p.label):
                stmt, wit = make_instance(p, random.Random(7))
                op = B.Opening.of(wit.f, wit.s1, wit.s2)
                out = B.ring_open_check(p, stmt.A1, stmt.A2, stmt.t, op.f, op.s1, op.s2)
                self.assertTrue(out["ok"], out["failures"])

                bad_f = [list(a) for a in wit.f]
                bad_f[0][0] = (bad_f[0][0] + 1) % p.q
                self.assertFalse(B.ring_open_check(p, stmt.A1, stmt.A2, stmt.t,
                                                   bad_f, op.s1, op.s2)["ok"])

                bad_s2 = [list(a) for a in wit.s2]
                bad_s2[0][0] = (bad_s2[0][0] + 1) % p.q
                self.assertFalse(B.ring_open_check(p, stmt.A1, stmt.A2, stmt.t,
                                                   op.f, op.s1, bad_s2)["ok"])

    def test_shape_is_checked_before_arithmetic(self):
        p = params()[0]
        out = B.ring_open_check(p, [], [], [], [], [], [])
        self.assertFalse(out["ok"])
        self.assertIn("shape: A1", out["failures"])


class TestRingJudgeOpenings(unittest.TestCase):
    def _two_openings_with_zero_A1(self, p, rng):
        A1 = zero_A(p, p.r1 * p.n * p.alpha)
        A2 = [[[rng.randrange(p.q) for _ in range(p.d)]
               for _ in range(p.r2 * p.n * p.alpha)] for _ in range(p.n)]
        f0 = [[0] * p.d for _ in range(p.capacity)]
        f1 = [list(a) for a in f0]
        f1[0][0] = 1
        ops = []
        for f in (f0, f1):
            t, s1, s2, _, _ = commit(p, A1, A2, f)
            ops.append((t, B.Opening.of(f, s1, s2)))
        return A1, A2, ops

    def test_distinct_f_openings_are_reported_without_sis_gate(self):
        for p in params():
            with self.subTest(p=p.label):
                rng = random.Random(8)
                A1, A2, ops = self._two_openings_with_zero_A1(p, rng)
                t0, op0 = ops[0]
                t1, op1 = ops[1]
                self.assertEqual(t0, t1)
                out = B.judge_openings(p, A1, A2, t0, op0, op1)
                self.assertTrue(out["binding_broken"], out)
                self.assertFalse(out["full_gate"])
                self.assertEqual(out["sis_extraction"], "not_implemented")
                self.assertEqual(out["open_check"], [True, True])
                self.assertTrue(out["delta"]["f_nonzero"])
                self.assertTrue(out["delta"]["A1_delta_s1_zero"])
                self.assertTrue(out["delta"]["G_delta_s1_equals_A2_delta_s2"])
                self.assertLessEqual(out["delta"]["norm_s1"], out["delta"]["bound_2beta1"])
                self.assertLessEqual(out["delta"]["norm_s2"], out["delta"]["bound_2beta2"])


class TestRingEvaluationBindingObservation(unittest.TestCase):
    def _zero_A1_instance(self, p, rng, index=0, coeff=0):
        A1 = zero_A(p, p.r1 * p.n * p.alpha)
        A2 = [[[rng.randrange(p.q) for _ in range(p.d)]
               for _ in range(p.r2 * p.n * p.alpha)] for _ in range(p.n)]
        f0 = [[0] * p.d for _ in range(p.capacity)]
        f1 = [list(a) for a in f0]
        f1[index][coeff] = 1
        ops = []
        for f in (f0, f1):
            t, s1, s2, _, _ = commit(p, A1, A2, f)
            ops.append((t, B.Opening.of(f, s1, s2)))
        return A1, A2, ops

    def test_distinct_values_both_accepted_with_fresh_challenges(self):
        for p in params():
            with self.subTest(p=p.label):
                rng = random.Random(9)
                A1, A2, ops = self._zero_A1_instance(p, rng)
                t0, op0 = ops[0]
                t1, op1 = ops[1]
                self.assertEqual(t0, t1)
                out = B.evaluation_binding_observation(
                    p, A1, A2, t0, op0, op1, [[0] * p.d], verifier_seed=3, max_points=4)
                self.assertEqual(out["status"], "observed_distinct_values_both_accepted", out)
                self.assertEqual(out["accepted"], [True, True])
                self.assertNotEqual(out["u"][0], out["u"][1])

    def test_invalid_opening_is_not_observed(self):
        p = params()[0]
        rng = random.Random(10)
        A1, A2, ops = self._zero_A1_instance(p, rng)
        t0, op0 = ops[0]
        _, op1 = ops[1]
        bad_f = [list(a) for a in op1.f]
        bad_f[0][0] ^= 1
        out = B.evaluation_binding_observation(
            p, A1, A2, t0, op0, B.Opening.of(bad_f, op1.s1, op1.s2),
            [[0] * p.d], verifier_seed=3, max_points=4)
        self.assertEqual(out["status"], "invalid_opening")

    def test_point_without_distinguishing_value_is_not_observed(self):
        p = params()[0]
        rng = random.Random(11)
        A1, A2, ops = self._zero_A1_instance(p, rng, index=1)
        t0, op0 = ops[0]
        # f の差は 2 番目の係数にあり、z=0 ではその単項式が消えるので u が一致する
        out = B.evaluation_binding_observation(
            p, A1, A2, t0, op0, ops[1][1], [[0] * p.d],
            verifier_seed=3, max_points=4)
        self.assertEqual(out["status"], "no_distinguishing_point_within_cap")


if __name__ == "__main__":
    unittest.main()
