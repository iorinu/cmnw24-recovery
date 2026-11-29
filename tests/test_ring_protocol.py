"""Appendix A Fig. 7（9 ラウンド対話型証明）のテスト。

- 正直な証明者の証明が独立な検証者に受理されること
- 各メッセージ・チャレンジ・ステートメントを改ざんすると拒否されること
- コミットメントと評価値を、テスト内の素朴な計算で独立に検算すること
"""

import copy
import random
import unittest

from cmnw24_ring.params import tiny_presets
from cmnw24_ring.scheme import Prover, make_instance, run_session, verify

from tests.test_ring_arith import naive_negacyclic


def nmul(p, a, b):
    return naive_negacyclic(a, b, p.q)


def nadd(p, a, b):
    return [(x + y) % p.q for x, y in zip(a, b)]


def ndot(p, xs, ys):
    acc = [0] * p.d
    for a, b in zip(xs, ys):
        acc = nadd(p, acc, nmul(p, a, b))
    return acc


def const(p, c):
    return [c % p.q] + [0] * (p.d - 1)


def params():
    # 読み込み時ではなく各テストの実行時に評価する（RED を各テスト単位で観測するため）
    return list(tiny_presets().values())


class TestCommitmentAndEvaluation(unittest.TestCase):
    def test_commitment_relation_naive(self):
        # Eq.(18) の関係を素朴な演算で検算：f = G s2, G s1 = (I⊗A2) s2, t = (I⊗A1) s1, 桁は [0,δ)
        for p in params():
            with self.subTest(p=p.label):
                stmt, wit = make_instance(p, random.Random(10))
                a, dl = p.alpha, p.delta
                blk2 = p.r2 * p.n * a
                blk1 = p.r1 * p.n * a
                # G_m s：α 個ずつ Σ δ^k s[iα+k]
                def gad(s):
                    return [
                        [sum(s[i * a + k][c] * dl**k for k in range(a)) % p.q for c in range(p.d)]
                        for i in range(len(s) // a)
                    ]
                self.assertEqual(len(wit.s2), p.r0 * p.r1 * blk2)
                self.assertEqual(len(wit.s1), p.r0 * blk1)
                self.assertEqual(gad(wit.s2), wit.f)
                As2 = [ndot(p, stmt.A2[row], wit.s2[b * blk2:(b + 1) * blk2])
                       for b in range(p.r0 * p.r1) for row in range(p.n)]
                self.assertEqual(gad(wit.s1), As2)
                t = [ndot(p, stmt.A1[row], wit.s1[b * blk1:(b + 1) * blk1]) for b in range(p.r0) for row in range(p.n)]
                self.assertEqual(stmt.t, t)
                for s in wit.s1 + wit.s2:
                    self.assertTrue(all(0 <= c < dl for c in s))
                # パディング部分は 0
                for k in range(p.L, p.capacity):
                    self.assertEqual(wit.f[k], [0] * p.d)

    def test_evaluation_is_horner(self):
        # u = Σ_{k<L} f_k z^k を Horner 法で独立に計算して比較
        for p in params():
            with self.subTest(p=p.label):
                stmt, wit = make_instance(p, random.Random(11))
                acc = [0] * p.d
                for k in reversed(range(p.L)):
                    acc = nadd(p, nmul(p, acc, stmt.z), wit.f[k])
                self.assertEqual(stmt.u, acc)


class TestFig7(unittest.TestCase):
    def setUp(self):
        self.cases = []
        for p in params():
            rng = random.Random(20)
            stmt, wit = make_instance(p, rng)
            tr = run_session(p, stmt, Prover(p, stmt, wit), rng)
            self.cases.append((p, stmt, wit, tr))

    def test_honest_accepted(self):
        for p in params():
            for seed in range(5):
                with self.subTest(p=p.label, seed=seed):
                    rng = random.Random(100 + seed)
                    stmt, wit = make_instance(p, rng)
                    prover = Prover(p, stmt, wit)
                    for _ in range(3):
                        tr = run_session(p, stmt, prover, rng)
                        ok, why = verify(p, stmt, tr)
                        self.assertTrue(ok, why)

    def test_message_shapes(self):
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                self.assertEqual(len(tr.v0), p.r0)
                self.assertEqual(len(tr.c1), p.r0)
                self.assertEqual(len(tr.y1), p.r1 * p.n * p.alpha)
                self.assertEqual(len(tr.v1), p.r1)
                self.assertEqual(len(tr.P), p.lam * p.r2 * p.n * p.alpha * p.d)
                self.assertEqual(len(tr.p), p.lam * p.r1)
                self.assertEqual(len(tr.B), p.l)
                self.assertEqual(len(tr.gamma), p.l * p.r1)
                self.assertEqual(len(tr.c2), p.r1)
                self.assertEqual(len(tr.y2), p.r2 * p.n * p.alpha)

    def test_y1_is_challenge_combination(self):
        # y1 = (c1^T ⊗ I) s1 を素朴に検算
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                blk = p.r1 * p.n * p.alpha
                expect = []
                for w in range(blk):
                    expect.append(ndot(p, tr.c1, [wit.s1[i * blk + w] for i in range(p.r0)]))
                self.assertEqual(tr.y1, expect)

    def test_tampered_messages_rejected(self):
        fields = ["v0", "y1", "v1", "p", "gamma", "y2"]
        for p, stmt, wit, tr in self.cases:
            for name in fields:
                with self.subTest(p=p.label, field=name):
                    bad = copy.deepcopy(tr)
                    val = getattr(bad, name)
                    if name == "p":
                        val[0] = (val[0] + 1) % p.q
                    else:
                        val[0] = nadd(p, val[0], const(p, 1))
                    ok, why = verify(p, stmt, bad)
                    self.assertFalse(ok)

    def test_gamma_nonconstant_coeff_tamper_rejected(self):
        # γ の定数項以外を変えても N·y2 = (c2^T⊗I_l)γ の検査で拒否される
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                bad = copy.deepcopy(tr)
                bad.gamma[0][1] = (bad.gamma[0][1] + 1) % p.q
                self.assertFalse(verify(p, stmt, bad)[0])

    def test_tampered_challenges_rejected(self):
        # 応答を変えずにチャレンジだけ変えると拒否される
        for p, stmt, wit, tr in self.cases:
            for name in ["c1", "c2", "P", "B"]:
                with self.subTest(p=p.label, field=name):
                    bad = copy.deepcopy(tr)
                    if name in ("c1", "c2"):
                        v = getattr(bad, name)
                        v[0] = list(v[0])
                        c = v[0][0] if v[0][0] <= p.q // 2 else v[0][0] - p.q
                        # C の中に留まるよう ±1 する
                        v[0][0] = (c + 1 if c < p.kappa else c - 1) % p.q
                    elif name == "P":
                        # 0 でない e の係数に効くよう、全行の先頭付近を書き換える
                        P = bytearray(bad.P)
                        W = len(P) // p.lam
                        for t in range(p.lam):
                            for c in range(W):
                                P[t * W + c] = (P[t * W + c] + 1) % 3
                        bad.P = bytes(P)
                    else:
                        bad.B[0][0] = (bad.B[0][0] + 1) % p.q
                    self.assertFalse(verify(p, stmt, bad)[0])

    def test_wrong_statement_rejected(self):
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                for name in ("u", "t"):
                    bad = copy.deepcopy(stmt)
                    if name == "u":
                        bad.u = nadd(p, bad.u, const(p, 1))
                    else:
                        bad.t[0] = nadd(p, bad.t[0], const(p, 1))
                    self.assertFalse(verify(p, bad, tr)[0])

    def test_malformed_rejected_without_crash(self):
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                for mutate in (
                    lambda t: t.y2.pop(),
                    lambda t: t.c1.append([0] * p.d),
                    lambda t: setattr(t, "P", t.P[:-1]),
                    lambda t: setattr(t, "P", b"\x05" + t.P[1:]),  # 3 値でない
                    lambda t: t.gamma.pop(),
                    lambda t: t.y1[0].append(0),
                ):
                    bad = copy.deepcopy(tr)
                    mutate(bad)
                    self.assertFalse(verify(p, stmt, bad)[0])

    def test_challenge_outside_space_rejected(self):
        # ‖c‖ > κ のチャレンジは C の元でないので拒否
        for p, stmt, wit, tr in self.cases:
            with self.subTest(p=p.label):
                bad = copy.deepcopy(tr)
                bad.c1[0] = [(p.kappa + 1) % p.q] + bad.c1[0][1:]
                self.assertFalse(verify(p, stmt, bad)[0])

    def test_norm_check_rejects_long_witness(self):
        # 短くない opening：s1 の桁 0 に δM を足し桁 1 から M を引く（G s1 は不変）。
        # t をテスト内で独立に計算し直すと代数的な関係はすべて成り立つが、‖y1‖ ≤ β1 だけで拒否される
        for p in params():
            with self.subTest(p=p.label):
                rng = random.Random(30)
                stmt, wit = make_instance(p, rng)
                M = -(-4 * p.beta1 // p.delta)  # δM ≥ 4β1
                long_wit = copy.deepcopy(wit)
                long_wit.s1[0][0] = (long_wit.s1[0][0] + p.delta * M) % p.q
                long_wit.s1[1][0] = (long_wit.s1[1][0] - M) % p.q
                blk1 = p.r1 * p.n * p.alpha
                stmt2 = copy.deepcopy(stmt)
                stmt2.t = [ndot(p, stmt.A1[row], long_wit.s1[b * blk1:(b + 1) * blk1])
                           for b in range(p.r0) for row in range(p.n)]
                tr = run_session(p, stmt2, Prover(p, stmt2, long_wit), rng)
                ok, why = verify(p, stmt2, tr)
                self.assertFalse(ok)
                self.assertEqual(why, ["norm_y1"])


if __name__ == "__main__":
    unittest.main()
