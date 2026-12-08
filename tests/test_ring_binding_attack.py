"""A2 kernel binding 攻撃の構成と検査の回帰テスト。"""

from __future__ import annotations

import unittest

from cmnw24_ring.binding_attack import (
    a2_kernel_lattice,
    attack_from_a2_kernel,
    check_kernel_vector,
    openings_from_a2_kernel,
    row_to_full_vector,
)
from cmnw24_ring.params import RingParams


def make_params() -> RingParams:
    return RingParams(q=13, d=2, n=2, delta=2, kappa=1, lam=4,
                      r0=1, r1=1, r2=1, L=2, label="binding-attack-test")


def ring_const(p: RingParams, c: int) -> list[int]:
    return [c % p.q] + [0] * (p.d - 1)


def synthetic_A2(p: RingParams) -> list:
    """先頭 3 列だけ 1 の A2。y=(1,-1,0) が kernel に入る。"""
    total = p.r2 * p.n * p.alpha
    return [[ring_const(p, 1) if j < 3 else ring_const(p, 0) for j in range(total)]
            for _ in range(p.n)]


def synthetic_A1(p: RingParams) -> list:
    return [[ring_const(p, 1) for _ in range(p.r1 * p.n * p.alpha)] for _ in range(p.n)]


class KernelLatticeTest(unittest.TestCase):
    def test_shape_and_rows_are_kernel_vectors(self):
        p = make_params()
        A2 = synthetic_A2(p)
        lat = a2_kernel_lattice(p, A2, [0, 1, 2])
        self.assertEqual(lat.dimension, 6)
        self.assertEqual(lat.q_row_count, 2)
        self.assertEqual(lat.free_dimension, 4)
        self.assertEqual(len(lat.basis), 6)
        self.assertEqual(lat.pivot_cols, (0,))
        self.assertEqual(lat.free_cols, (1, 2))
        for row in lat.basis:
            full = row_to_full_vector(lat, row)
            self.assertEqual(check_kernel_vector(p, A2, full)["A2_zero"], True)
        self.assertTrue(any(check_kernel_vector(p, A2, row_to_full_vector(lat, row))["G_nonzero"]
                            for row in lat.basis))

    def test_rejects_residual_non_unit_pivot(self):
        p = make_params()
        total = p.r2 * p.n * p.alpha
        x = [1, 5]
        A2 = [[x] + [ring_const(p, 0)] * (total - 1),
              [ring_const(p, 0), ring_const(p, 1)] + [ring_const(p, 0)] * (total - 2)]
        with self.assertRaisesRegex(ValueError, "残差"):
            a2_kernel_lattice(p, A2, [0, 1, 2])

    def test_rejects_bad_subset(self):
        p = make_params()
        A2 = synthetic_A2(p)
        with self.assertRaises(ValueError):
            a2_kernel_lattice(p, A2, [0, 0, 1])
        with self.assertRaises(ValueError):
            a2_kernel_lattice(p, A2, [0, 1, 10])
        with self.assertRaises(ValueError):
            a2_kernel_lattice(p, A2, [0, 1])


class KernelOpeningTest(unittest.TestCase):
    def test_two_openings_pass_and_full_gate_stays_closed(self):
        p = make_params()
        A2 = synthetic_A2(p)
        A1 = synthetic_A1(p)
        y = [ring_const(p, 1), ring_const(p, -1), ring_const(p, 0)]
        out = attack_from_a2_kernel(p, A1, A2, y, [0, 1, 2])
        self.assertTrue(out["kernel"]["A2_zero"])
        self.assertTrue(out["kernel"]["G_nonzero"])
        self.assertEqual(out["kernel"]["norm"], 1)
        self.assertEqual(out["open_check"], [{"ok": True, "failures": []},
                                             {"ok": True, "failures": []}])
        self.assertTrue(out["judge"]["binding_broken"])
        self.assertFalse(out["judge"]["full_gate"])
        self.assertEqual(out["judge"]["sis_extraction"], "not_implemented")
        self.assertTrue(out["judge"]["f_distinct_mod_q"])

    def test_non_contiguous_subset_positions_are_respected(self):
        p = make_params()
        total = p.r2 * p.n * p.alpha
        A2 = [[ring_const(p, 1) if j < 4 else ring_const(p, 0) for j in range(total)]
              for _ in range(p.n)]
        y = [ring_const(p, 1), ring_const(p, -1), ring_const(p, 0)]
        out = attack_from_a2_kernel(p, synthetic_A1(p), A2, y, [0, 2, 3])
        self.assertTrue(out["kernel"]["A2_zero"])
        self.assertTrue(out["judge"]["binding_broken"])
        self.assertTrue(out["judge"]["f_distinct_mod_q"])

    def test_zero_kernel_vector_is_rejected(self):
        p = make_params()
        A2 = synthetic_A2(p)
        y = [ring_const(p, 0), ring_const(p, 0), ring_const(p, 0)]
        with self.assertRaisesRegex(ValueError, "G y"):
            openings_from_a2_kernel(p, synthetic_A1(p), A2, y, [0, 1, 2])

    def test_norm_gate_is_enforced(self):
        p = make_params()
        A2 = synthetic_A2(p)
        y = [ring_const(p, p.beta2 + 1), ring_const(p, -(p.beta2 + 1)), ring_const(p, 0)]
        check = check_kernel_vector(p, A2, y, [0, 1, 2])
        self.assertTrue(check["A2_zero"])
        self.assertFalse(check["within_beta2"])
        with self.assertRaisesRegex(ValueError, "β2"):
            openings_from_a2_kernel(p, synthetic_A1(p), A2, y, [0, 1, 2])


if __name__ == "__main__":
    unittest.main()
