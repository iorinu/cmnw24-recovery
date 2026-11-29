"""Fig. 6 の基本対話型方式：完全性（証明受理）と改ざん拒否のテスト。"""

import copy
import dataclasses
import random
import unittest

from cmnw24_recovery.field import prev_prime
from cmnw24_recovery.params import Params
from cmnw24_recovery.scheme import (
    evaluate,
    make_instance,
    open_check,
    random_challenge,
    relation_holds,
    run_session,
    verify,
)

CONFIGS = [
    # (説明, Params)
    ("progress-like", Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2)),
    ("ell=1", Params(q=257, n=1, r=3, kappa=1, tau=1, ell=1, delta=4)),
    ("n2-k2", Params(q=7681, n=2, r=2, kappa=2, tau=1, ell=2, delta=16)),
    ("tau2", Params(q=7681, n=1, r=2, kappa=1, tau=2, ell=2, delta=8)),
    ("ell3", Params(q=2**31 - 1, n=2, r=2, kappa=2, tau=2, ell=3, delta=2**8)),
    ("q60", Params(q=prev_prime(2**60), n=1, r=4, kappa=1, tau=1, ell=2, delta=2**20)),
]


def honest_session(p, stmt, wit, rng):
    return run_session(p, stmt, wit, lambda i: random_challenge(p, rng))


class TestCompleteness(unittest.TestCase):
    def test_commit_open_and_relation(self):
        for name, p in CONFIGS:
            with self.subTest(name):
                rng = random.Random(10)
                stmt, wit = make_instance(p, rng)
                self.assertTrue(open_check(p, stmt.A, stmt.t, wit.f, wit.s))
                self.assertTrue(relation_holds(p, stmt, wit))
                self.assertEqual(evaluate(p, stmt.X, wit.f), stmt.u)
                # 正規の opening は G^{-1} の桁なので 0 ≤ s < δ
                for s in wit.s:
                    self.assertTrue(all(0 <= x < p.delta for x in s))

    def test_honest_sessions_accepted(self):
        for name, p in CONFIGS:
            with self.subTest(name):
                rng = random.Random(11)
                stmt, wit = make_instance(p, rng)
                for _ in range(5):
                    tr = honest_session(p, stmt, wit, rng)
                    ok, reason = verify(p, stmt, tr)
                    self.assertTrue(ok, reason)
                    # ラウンド数: z_0..z_ℓ と C_1..C_ℓ
                    self.assertEqual(len(tr.y), p.ell + 1)
                    self.assertEqual(len(tr.C), p.ell)
                    for i in range(p.ell + 1):
                        self.assertEqual(len(tr.y[i]), p.dims()["y"])
                        self.assertEqual(len(tr.v[i]), p.dims()["v"])
                        # Lemma 2: ‖y_i‖ ≤ (rκ)^i β
                        self.assertLessEqual(max(abs(x) for x in tr.y[i]), p.beta_y(i))

    def test_y0_is_s0(self):
        p = CONFIGS[0][1]
        rng = random.Random(12)
        stmt, wit = make_instance(p, rng)
        tr = honest_session(p, stmt, wit, rng)
        self.assertEqual(tr.y[0], wit.s[0])

    def test_literal_global_gadget_breaks_completeness(self):
        # §3 の G_{n,α,q} = g ⊗ I_n を G_{rκnτ} にそのまま当てはめると折り畳みと可換にならない
        for name, p in CONFIGS[:3]:
            with self.subTest(name):
                pg = dataclasses.replace(p, gadget_layout="global")
                rng = random.Random(13)
                stmt, wit = make_instance(pg, rng)
                self.assertTrue(open_check(pg, stmt.A, stmt.t, wit.f, wit.s))
                rejected = 0
                for _ in range(5):
                    ok, _ = verify(pg, stmt, honest_session(pg, stmt, wit, rng))
                    rejected += not ok
                self.assertGreater(rejected, 0)


class TestSoundnessChecks(unittest.TestCase):
    def setUp(self):
        self.p = Params(q=7681, n=2, r=2, kappa=2, tau=1, ell=2, delta=16)
        self.rng = random.Random(20)
        self.stmt, self.wit = make_instance(self.p, self.rng)
        self.tr = honest_session(self.p, self.stmt, self.wit, self.rng)
        self.assertTrue(verify(self.p, self.stmt, self.tr)[0])

    def assertRejected(self, tr, stmt=None):
        ok, reason = verify(self.p, stmt or self.stmt, tr)
        self.assertFalse(ok)
        return reason

    def test_tamper_each_y_and_v(self):
        for i in range(self.p.ell + 1):
            for field in ("y", "v"):
                with self.subTest(i=i, field=field):
                    tr = copy.deepcopy(self.tr)
                    getattr(tr, field)[i][0] += 1
                    self.assertRejected(tr)

    def test_tamper_challenge(self):
        # チャレンジだけ差し替える。差し替え後のチャレンジに対する正直な応答と
        # 一致しない場合に限り拒否されるべき（例: C_1 の列が全 0 だと y_1 の該当部分が 0 になり、
        # C_2 のその行を変えても正直な応答は変わらない＝正当なトランスクリプトのまま）。
        rejected_any = False
        for i in range(self.p.ell):
            for a in range(self.p.r * self.p.kappa):
                for k in range(self.p.kappa):
                    with self.subTest(i=i, a=a, k=k):
                        tr = copy.deepcopy(self.tr)
                        tr.C[i][a][k] ^= 1
                        cs = tr.C
                        honest = run_session(self.p, self.stmt, self.wit, lambda j: cs[j])
                        same = honest.y == tr.y and honest.v == tr.v
                        ok, _ = verify(self.p, self.stmt, tr)
                        self.assertEqual(ok, same)
                        rejected_any |= not ok
        self.assertTrue(rejected_any)

    def test_wrong_u_rejected(self):
        stmt = copy.deepcopy(self.stmt)
        stmt.u[0] = (stmt.u[0] + 1) % self.p.q
        self.assertRejected(self.tr, stmt)

    def test_wrong_t_rejected(self):
        stmt = copy.deepcopy(self.stmt)
        stmt.t[0] = (stmt.t[0] + 1) % self.p.q
        self.assertRejected(self.tr, stmt)

    def test_norm_check(self):
        # y_0 に A の核ベクトル（mod q）を足すと線形検査は通るがノルム検査で拒否される
        p, tr = self.p, copy.deepcopy(self.tr)
        y0 = tr.y[0]
        big = [0] * len(y0)
        big[0] = p.q  # q·e_0 は mod q で 0 なので線形検査は不変
        tr.y[0] = [a + b for a, b in zip(y0, big)]
        reason = self.assertRejected(tr)
        self.assertIn("norm", reason)

    def test_malformed_lengths(self):
        tr = copy.deepcopy(self.tr)
        tr.y[1] = tr.y[1][:-1]
        self.assertRejected(tr)
        tr = copy.deepcopy(self.tr)
        tr.C[0] = tr.C[0][:-1]
        self.assertRejected(tr)
        tr = copy.deepcopy(self.tr)
        tr.C[0][0][0] = 2  # チャレンジ空間 {0,1} の外
        self.assertRejected(tr)


if __name__ == "__main__":
    unittest.main()
