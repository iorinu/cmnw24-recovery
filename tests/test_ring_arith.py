"""R_q = Z_q[X]/(X^d+1) の演算と Table 4 パラメータのテスト（Appendix A 方式用）。

期待値は手計算か、テスト内に独立に書いた素朴な実装から作る（本体の関数は使わない）。
"""

import math
import random
import unittest

from cmnw24_recovery.field import is_prime
from cmnw24_ring.params import TABLE4, RingParams, prime_5mod8_below, table4_params, tiny_presets
from cmnw24_ring.ring import Ring


def naive_negacyclic(a, b, q):
    """テスト用の独立実装：教科書どおりの積を取り、X^d = -1 で折り返す。"""
    d = len(a)
    full = [0] * (2 * d)
    for i in range(d):
        for j in range(d):
            full[i + j] += a[i] * b[j]
    return [(full[k] - full[k + d]) % q for k in range(d)]


class TestRingArithmetic(unittest.TestCase):
    def test_hand_computed_product(self):
        # (1+2X+3X^2+4X^3)(5+6X+7X^2+8X^3) mod (X^4+1, 13) を手計算すると
        # 通常の積の係数は [5,16,34,60,61,52,32]、折り返して [5-61, 16-52, 34-32, 60] = [-56,-36,2,60]
        # mod 13 で [9, 3, 2, 8]
        R = Ring(13, 4)
        self.assertEqual(R.mul([1, 2, 3, 4], [5, 6, 7, 8]), [9, 3, 2, 8])

    def test_x_to_the_d_is_minus_one(self):
        # X^(d-1) · X = X^d = -1
        R = Ring(13, 4)
        self.assertEqual(R.mul([0, 0, 0, 1], [0, 1, 0, 0]), [12, 0, 0, 0])

    def test_kronecker_matches_naive(self):
        rng = random.Random(1)
        for q, d in ((13, 4), (2**20 - 3, 8), (prime_5mod8_below(2**60), 32)):
            R = Ring(q, d)
            for _ in range(20):
                a = [rng.randrange(q) for _ in range(d)]
                b = [rng.randrange(q) for _ in range(d)]
                self.assertEqual(R.mul(a, b), naive_negacyclic(a, b, q))

    def test_dot_matches_naive(self):
        rng = random.Random(2)
        q, d = prime_5mod8_below(2**60), 32
        R = Ring(q, d)
        xs = [[rng.randrange(q) for _ in range(d)] for _ in range(50)]
        ys = [[rng.randrange(q) for _ in range(d)] for _ in range(50)]
        expect = [0] * d
        for a, b in zip(xs, ys):
            expect = [(u + v) % q for u, v in zip(expect, naive_negacyclic(a, b, q))]
        self.assertEqual(R.dot(xs, ys), expect)

    def test_sigma_inverse_and_inner_product(self):
        # σ_{-1}: X -> X^{-1}。d=4 なら X^{-1} = -X^3 なので [1,2,3,4] -> [1,-4,-3,-2]
        q = 13
        R = Ring(q, 4)
        self.assertEqual(R.sigma_inv([1, 2, 3, 4]), [1, (-4) % q, (-3) % q, (-2) % q])
        # σ_{-1}(f)·g の定数項は係数ベクトルの内積（Appendix A 冒頭）
        rng = random.Random(3)
        for _ in range(20):
            f = [rng.randrange(q) for _ in range(4)]
            g = [rng.randrange(q) for _ in range(4)]
            const = naive_negacyclic(R.sigma_inv(f), g, q)[0]
            self.assertEqual(const, sum(a * b for a, b in zip(f, g)) % q)

    def test_inverse_and_zero_divisor(self):
        q = 13  # 13 ≡ 5 (mod 8)
        R = Ring(q, 4)
        rng = random.Random(4)
        for _ in range(20):
            a = [rng.randrange(q) for _ in range(4)]
            inv = R.inv(a)
            if inv is not None:
                self.assertEqual(naive_negacyclic(a, inv, q), [1, 0, 0, 0])
        # 5^2 = 25 ≡ -1 (mod 13) なので X^4+1 = (X^2-5)(X^2+5)。X^2-5 は零因子で逆元をもたない
        self.assertIsNone(R.inv([(-5) % q, 0, 1, 0]))
        self.assertEqual(naive_negacyclic([(-5) % q, 0, 1, 0], [5, 0, 1, 0], q), [0, 0, 0, 0])

    def test_small_norm_elements_are_units(self):
        # [LS18]: q ≡ 5 (mod 8) なら 0 < ‖f‖ < sqrt(q/2) の元は可逆。チャレンジの差が可逆である根拠
        q = prime_5mod8_below(2**20)
        R = Ring(q, 8)
        rng = random.Random(5)
        for _ in range(30):
            a = [rng.randrange(-16, 17) % q for _ in range(8)]
            if any(a):
                self.assertIsNotNone(R.inv(a))

    def test_center_and_norm(self):
        R = Ring(13, 4)
        self.assertEqual(R.center(12), -1)
        self.assertEqual(R.center(6), 6)
        self.assertEqual(R.center(7), -6)
        self.assertEqual(R.norm([0, 12, 3, 7]), 6)


class TestTable4Params(unittest.TestCase):
    def test_prime_choice(self):
        q = prime_5mod8_below(2**60)
        self.assertTrue(is_prime(q))
        self.assertEqual(q % 8, 5)
        self.assertEqual(q.bit_length(), 60)
        # q より大きく 2^60 未満で ≡5 (mod 8) の数はすべて合成数（＝条件を満たす最大の素数）
        for k in range(q + 8, 2**60, 8):
            self.assertFalse(is_prime(k))

    def test_table4_values_transcribed(self):
        # 論文 Table 4 の数値（PDF p.38 を目視確認した値）
        self.assertEqual(
            TABLE4[12],
            dict(L=2**12, log_q=60, d=32, n=76, alpha=3, kappa=8, l=3, r0=6, r1=3, r2=3,
                 commitment_kb=106, proof_kb=185),
        )
        self.assertEqual((TABLE4[16]["r0"], TABLE4[16]["r1"], TABLE4[16]["r2"], TABLE4[16]["n"]), (13, 9, 8, 69))
        self.assertEqual((TABLE4[20]["r0"], TABLE4[20]["r1"], TABLE4[20]["r2"], TABLE4[20]["n"]), (29, 28, 17, 76))

    def test_table4_row12_derived(self):
        p = table4_params(12)
        self.assertEqual(p.d, 32)
        self.assertEqual(p.delta, 2**20)
        self.assertEqual(p.alpha, 3)  # ⌈log_δ q⌉ が表の α と一致
        self.assertEqual(p.l, 3)  # ⌈λ/log q⌉ = ⌈128/60⌉
        self.assertEqual(p.capacity, 6 * 3 * 3 * 76)  # r0 r1 r2 n = 4104
        self.assertEqual(p.padding, 4104 - 4096)  # L = 2^12 に対し 8 個のゼロ詰め
        # A.3: コミットメントは r0·n·d·⌈log q⌉ ビット = 6·76·32·60 = 875520 ビット = 109440 バイト ≈ 106.9 KiB
        self.assertEqual(p.commitment_bits(), 875520)
        self.assertEqual(math.floor(p.commitment_bits() / 8 / 1024), 106)
        # Lemma 5 の完全性条件の境界値（β = δ-1）
        beta = 2**20 - 1
        self.assertEqual(p.beta1, beta * 6 * 8 * 32)
        self.assertEqual(p.beta_p, p.beta1 * 3 * 76 * 3 * 32)
        self.assertEqual(p.beta2, p.beta1 * 3 * 8 * 32)
        self.assertTrue(all(p.checks().values()), p.checks())

    def test_other_rows_capacity(self):
        # 2^16 列は r0 r1 r2 n = 64584 < 65536 で容量不足、2^20 列は 1049104 ≥ 2^20
        p16, p20 = table4_params(16), table4_params(20)
        self.assertEqual(p16.capacity, 64584)
        self.assertFalse(p16.checks()["capacity_ge_L"])
        self.assertEqual(p20.capacity, 1049104)
        self.assertTrue(p20.checks()["capacity_ge_L"])
        self.assertEqual(p20.l, 2)  # ⌈128/64⌉
        self.assertEqual(p16.alpha, 4)
        self.assertEqual(p20.alpha, 4)

    def test_tiny_presets_valid(self):
        for name, p in tiny_presets().items():
            with self.subTest(name=name):
                self.assertTrue(all(p.checks().values()), p.checks())

    def test_rejects_bad_q(self):
        with self.assertRaises(ValueError):
            RingParams(q=17, d=4, n=1, delta=2, kappa=1, lam=8, r0=2, r1=2, r2=2, L=8)  # 17 ≡ 1 (mod 8)


if __name__ == "__main__":
    unittest.main()
