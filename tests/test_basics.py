"""基本部品のテスト。期待値は手計算または素朴な密行列実装から独立に求めている。"""

import random
import unittest

from cmnw24_recovery.field import is_prime, prev_prime, rank_mod
from cmnw24_recovery.kron import (
    apply_I_kron_M,
    apply_CT_kron_I,
    gadget,
    gadget_inverse,
)
from cmnw24_recovery.params import Params, paper_dimension_findings
from cmnw24_recovery.scheme import evaluate, univariate_points


# ---- テスト専用の素朴な密行列実装（本体コードとは独立） ----
def naive_kron(a, b):
    """密行列の Kronecker 積 a ⊗ b を定義どおりに作る。"""
    ra, ca, rb, cb = len(a), len(a[0]), len(b), len(b[0])
    return [
        [a[i // rb][j // cb] * b[i % rb][j % cb] for j in range(ca * cb)]
        for i in range(ra * rb)
    ]


def identity(k):
    return [[1 if i == j else 0 for j in range(k)] for i in range(k)]


def matvec(m, v, q):
    return [sum(x * y for x, y in zip(row, v)) % q for row in m]


def naive_rank(rows, q):
    """教科書どおりの掃き出し法による rank（テスト用）。"""
    m = [list(r) for r in rows]
    rank, col = 0, 0
    ncols = len(m[0]) if m else 0
    while rank < len(m) and col < ncols:
        piv = next((i for i in range(rank, len(m)) if m[i][col] % q), None)
        if piv is None:
            col += 1
            continue
        m[rank], m[piv] = m[piv], m[rank]
        inv = pow(m[rank][col], -1, q)
        m[rank] = [x * inv % q for x in m[rank]]
        for i in range(len(m)):
            if i != rank and m[i][col] % q:
                c = m[i][col]
                m[i] = [(x - c * y) % q for x, y in zip(m[i], m[rank])]
        rank += 1
        col += 1
    return rank


class TestField(unittest.TestCase):
    def test_primes(self):
        # 既知の素数・合成数
        self.assertTrue(is_prime(257))
        self.assertTrue(is_prime(2**61 - 1))  # メルセンヌ素数
        self.assertFalse(is_prime(2**60 - 1))
        self.assertFalse(is_prime(561))  # カーマイケル数
        p = prev_prime(2**60)
        self.assertTrue(is_prime(p))
        self.assertLess(p, 2**60)
        self.assertTrue(all(not is_prime(k) for k in range(p + 1, 2**60)))

    def test_rank_matches_naive(self):
        rng = random.Random(1)
        for q in (2, 17, 257):
            for _ in range(30):
                rows = [[rng.randrange(q) for _ in range(6)] for _ in range(rng.randrange(1, 8))]
                # ランク落ちを作るため、ときどき線形結合の行を足す
                if len(rows) >= 2 and rng.random() < 0.5:
                    rows.append([(a + 3 * b) % q for a, b in zip(rows[0], rows[1])])
                self.assertEqual(rank_mod(rows, q), naive_rank(rows, q))


class TestGadget(unittest.TestCase):
    def test_hand_computed_digits(self):
        # q=17, δ=2 → α=5。13 = 1 + 4 + 8 → 下位桁から (1,0,1,1,0)
        self.assertEqual(gadget_inverse([13], n=1, alpha=5, delta=2), [1, 0, 1, 1, 0])
        # n=2 では 1 ブロック内が g ⊗ I_n（桁が外側, n が内側）: 3=(1,1,0,0,0), 5=(1,0,1,0,0)
        self.assertEqual(
            gadget_inverse([3, 5], n=2, alpha=5, delta=2),
            [1, 1, 1, 0, 0, 1, 0, 0, 0, 0],
        )
        # 2 ブロック (I_2 ⊗ G_1)
        self.assertEqual(
            gadget_inverse([13, 2], n=1, alpha=5, delta=2),
            [1, 0, 1, 1, 0, 0, 1, 0, 0, 0],
        )
        # δ=3: 16 = 1 + 2·3 + 1·9
        self.assertEqual(gadget_inverse([16], n=1, alpha=3, delta=3), [1, 2, 1])

    def test_gadget_roundtrip(self):
        rng = random.Random(2)
        q, delta = 257, 2
        p = Params(q=q, n=3, r=2, kappa=1, tau=1, ell=1, delta=delta)
        w = [rng.randrange(q) for _ in range(12)]
        s = gadget_inverse(w, n=3, alpha=p.alpha, delta=delta)
        self.assertEqual(gadget(s, n=3, alpha=p.alpha, delta=delta, q=q), w)
        self.assertTrue(all(0 <= x < delta for x in s))

    def test_alpha(self):
        self.assertEqual(Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2).alpha, 9)
        self.assertEqual(Params(q=17, n=1, r=2, kappa=1, tau=1, ell=2, delta=3).alpha, 3)
        q60 = prev_prime(2**60)
        self.assertEqual(Params(q=q60, n=1, r=2, kappa=1, tau=1, ell=2, delta=2**20).alpha, 3)
        self.assertEqual(Params(q=q60, n=1, r=2, kappa=1, tau=1, ell=2, delta=2**15).alpha, 4)


class TestKron(unittest.TestCase):
    def test_I_kron_M_matches_dense(self):
        rng = random.Random(3)
        q = 101
        for a, p_, c in [(1, 1, 3), (3, 2, 4), (4, 1, 2)]:
            m = [[rng.randrange(q) for _ in range(c)] for _ in range(p_)]
            v = [rng.randrange(q) for _ in range(a * c)]
            dense = naive_kron(identity(a), m)
            self.assertEqual(apply_I_kron_M(m, v, q), matvec(dense, v, q))

    def test_CT_kron_I_matches_dense(self):
        rng = random.Random(4)
        q = 101
        for rk, k, b in [(2, 1, 3), (6, 3, 2), (4, 2, 1)]:
            c = [[rng.randrange(2) for _ in range(k)] for _ in range(rk)]
            ct = [list(col) for col in zip(*c)]
            v = [rng.randrange(q) for _ in range(rk * b)]
            dense = naive_kron(ct, identity(b))
            self.assertEqual(apply_CT_kron_I(c, v, b, q), matvec(dense, v, q))
            # q=None は整数のまま（s_j の折り畳み用）
            exact = [sum(x * y for x, y in zip(row, v)) for row in dense]
            self.assertEqual(apply_CT_kron_I(c, v, b, None), exact)


class TestEvaluation(unittest.TestCase):
    def test_univariate_hand(self):
        # r=2, ℓ=1, n=κ=τ=1 → L=4, f = 1 + 2x + 3x^2 + 4x^3, x=2 → 49
        p = Params(q=101, n=1, r=2, kappa=1, tau=1, ell=1, delta=2)
        self.assertEqual(p.L, 4)
        X = univariate_points(p, 2)
        self.assertEqual(X, [[[1, 2]], [[1, 4]]])
        self.assertEqual(evaluate(p, X, [1, 2, 3, 4]), [49])

    def test_block_evaluations(self):
        # κ=2 では u は κn=2 個のブロック評価: f(x)=Σ(k+1)x^k (k<8), x=2
        p = Params(q=101, n=1, r=2, kappa=2, tau=1, ell=1, delta=2)
        self.assertEqual(p.L, 8)
        X = univariate_points(p, 2)
        u = evaluate(p, X, list(range(1, 9)))
        self.assertEqual(u, [49, 8])  # 5+12+28+64 = 109 ≡ 8
        # ブロック評価を x^{r^{ℓ+1}} で結合すると 1 本の多項式の値 1793 mod 101 = 76 になる
        self.assertEqual((u[0] + pow(2, 4, 101) * u[1]) % 101, 1793 % 101)

    def test_against_horner_random(self):
        rng = random.Random(5)
        q = 257
        p = Params(q=q, n=1, r=3, kappa=1, tau=1, ell=2, delta=2)
        f = [rng.randrange(q) for _ in range(p.L)]
        x = rng.randrange(q)
        acc = 0
        for c in reversed(f):
            acc = (acc * x + c) % q
        self.assertEqual(evaluate(p, univariate_points(p, x), f), [acc])


class TestDimensions(unittest.TestCase):
    def test_progress_setting_dims(self):
        # q=257, r=2, n=κ=τ=1, ℓ=2, δ=2 → α=9: |s_j| = r^{j+1}κnτα = 18, 36, 72
        p = Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2)
        d = p.dims()
        self.assertEqual(d["L"], 8)
        self.assertEqual(d["s"], [18, 36, 72])
        self.assertEqual(d["A"], (1, 18))
        self.assertEqual(d["t"], 1)
        self.assertEqual(d["u"], 1)
        self.assertEqual(d["y"], 18)
        self.assertEqual(d["v"], 2)

    def test_general_dims(self):
        p = Params(q=17, n=2, r=2, kappa=3, tau=2, ell=1, delta=2)
        d = p.dims()
        self.assertEqual(d["L"], 2**2 * 3 * 2 * 2)
        self.assertEqual(d["s"], [2 * 3 * 2 * 2 * 5, 4 * 3 * 2 * 2 * 5])
        self.assertEqual(d["A"], (2, 2 * 2 * 5))
        self.assertEqual(d["t"], 3 * 2 * 2)
        self.assertEqual(d["X"], (2, 4))

    def test_paper_typo_findings(self):
        # Open の (I_{r^{j+1}κnτ} ⊗ A) は n>1 で列数が s_{j+1} と合わない
        f1 = paper_dimension_findings(Params(q=17, n=1, r=2, kappa=1, tau=1, ell=2, delta=2))
        f2 = paper_dimension_findings(Params(q=17, n=2, r=2, kappa=1, tau=1, ell=2, delta=2))
        self.assertTrue(f1["open_with_extra_n_consistent"])
        self.assertFalse(f2["open_with_extra_n_consistent"])
        self.assertTrue(f2["relation_R_consistent"])


if __name__ == "__main__":
    unittest.main()
