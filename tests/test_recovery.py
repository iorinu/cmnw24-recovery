"""公開情報だけからの witness 復元・ランク不足の識別のテスト。"""

import copy
import inspect
import random
import unittest

from cmnw24_recovery.field import prev_prime
from cmnw24_recovery.kron import apply_CT_kron_I
from cmnw24_recovery.oracle import target_ranks
from cmnw24_recovery.params import Params
from cmnw24_recovery.recovery import composite_fold_matrix, recover
from cmnw24_recovery.scheme import make_instance, random_challenge, run_session


def sessions(p, stmt, wit, m, rng):
    return [run_session(p, stmt, wit, lambda i: random_challenge(p, rng)) for _ in range(m)]


SMALL = [
    Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2),
    Params(q=7681, n=2, r=2, kappa=2, tau=1, ell=2, delta=16),
    Params(q=7681, n=1, r=3, kappa=1, tau=2, ell=2, delta=8),
    Params(q=2**31 - 1, n=1, r=2, kappa=1, tau=1, ell=3, delta=2**4),
]


class TestCompositeFold(unittest.TestCase):
    def test_matches_sequential_folding(self):
        # 合成行列 M_t と、NextW の折り畳みを順に適用した結果が一致すること
        for p in SMALL:
            with self.subTest(p=p):
                rng = random.Random(30)
                B = p.r * p.n * p.tau * p.alpha
                for j in range(1, p.ell + 1):
                    Cs = [random_challenge(p, rng) for _ in range(j)]
                    s = [rng.randrange(-50, 50) for _ in range(p.dims()["s"][j])]
                    seq = s
                    for i, C in enumerate(Cs):
                        # i 回目の折り畳みでは (C^T ⊗ I_{r^{j-i} nτα})
                        seq = apply_CT_kron_I(C, seq, p.r ** (j - i) * p.n * p.tau * p.alpha, None)
                    M = composite_fold_matrix(p, Cs)
                    self.assertEqual(len(M), p.kappa)
                    self.assertEqual(len(M[0]), p.r**j * p.kappa)
                    direct = apply_CT_kron_I([list(c) for c in zip(*M)], s, B, None)
                    self.assertEqual(seq, direct)


class TestRecovery(unittest.TestCase):
    def test_signature_uses_public_info_only(self):
        params = list(inspect.signature(recover).parameters)
        self.assertEqual(params, ["params", "stmt", "transcripts"])

    def test_full_recovery_matches_truth(self):
        for p in SMALL:
            with self.subTest(p=p):
                rng = random.Random(31)
                stmt, wit = make_instance(p, rng)
                trs = sessions(p, stmt, wit, 6 * p.r**p.ell + 10, rng)
                res = recover(p, stmt, trs)
                self.assertEqual(res.status, "recovered", res.summary())
                self.assertEqual(res.witness.f, wit.f)
                self.assertEqual(res.witness.s, wit.s)
                self.assertTrue(res.checks["relation_holds"])
                self.assertTrue(res.checks["transcripts_reproduced"])
                last = res.layers[-1]
                self.assertEqual(last.rank, last.full_rank)
                # 計数による下界: s_ℓ には少なくとも r^ℓ 件が必要
                self.assertGreaterEqual(last.first_full_at, p.r**p.ell)

    def test_below_counting_bound_is_rank_deficient(self):
        # mκ 行 < r^ℓ κ 列なので、どんなチャレンジでも s_ℓ は線形に一意にならない
        for p in SMALL:
            with self.subTest(p=p):
                rng = random.Random(32)
                stmt, wit = make_instance(p, rng)
                m = p.r**p.ell - 1
                res = recover(p, stmt, sessions(p, stmt, wit, m, rng))
                self.assertEqual(res.status, "rank_deficient")
                self.assertIsNone(res.witness)
                last = res.layers[-1]
                self.assertLess(last.rank, last.full_rank)
                self.assertFalse(last.determined)
                self.assertGreater(last.nullity_dim, 0)
                # s_0 は y_0 として送られるので常に決まる
                self.assertTrue(res.layers[0].determined)
                self.assertEqual(res.partial["s"][0], wit.s[0])

    def test_repeated_challenge_stays_deficient(self):
        p = SMALL[0]
        rng = random.Random(33)
        stmt, wit = make_instance(p, rng)
        C = [random_challenge(p, rng) for _ in range(p.ell)]
        trs = [run_session(p, stmt, wit, lambda i: copy.deepcopy(C[i])) for _ in range(50)]
        res = recover(p, stmt, trs)
        self.assertEqual(res.status, "rank_deficient")
        self.assertLessEqual(res.layers[-1].rank, p.kappa)

    def test_tampered_transcripts_are_excluded(self):
        p = SMALL[1]
        rng = random.Random(34)
        stmt, wit = make_instance(p, rng)
        trs = sessions(p, stmt, wit, 60, rng)
        bad = copy.deepcopy(trs[0])
        bad.y[p.ell][0] += 1
        res = recover(p, stmt, [bad] + trs)
        self.assertEqual(res.rejected, [0])
        self.assertEqual(res.status, "recovered")
        self.assertEqual(res.witness.f, wit.f)

    def test_partial_layers(self):
        # r 件以上あれば s_1 は決まり得るが、s_2 はまだ決まらない状況
        p = Params(q=prev_prime(2**60), n=1, r=4, kappa=1, tau=1, ell=2, delta=2**20)
        rng = random.Random(35)
        stmt, wit = make_instance(p, rng)
        res = recover(p, stmt, sessions(p, stmt, wit, 12, rng))
        self.assertEqual(res.status, "rank_deficient")
        self.assertTrue(res.layers[1].determined)
        self.assertEqual(res.partial["s"][1], wit.s[1])
        self.assertFalse(res.layers[2].determined)


class TestDenseOracle(unittest.TestCase):
    def test_y_only_model_matches_structured_rank(self):
        # 密な線形モデル（y の観測のみ）での対象ランク = rank(D_j) × B
        for p in SMALL[:3]:
            with self.subTest(p=p):
                rng = random.Random(40)
                stmt, wit = make_instance(p, rng)
                B = p.r * p.n * p.tau * p.alpha
                for m in (1, 2, p.r**p.ell):
                    trs = sessions(p, stmt, wit, m, rng)
                    res = recover(p, stmt, trs)
                    tr_y = target_ranks(p, stmt, trs, model="y_only")
                    for j in range(1, p.ell + 1):
                        self.assertEqual(tr_y[f"s{j}"][0], res.layers[j].rank * B)

    def test_full_model_dominates_and_contains_truth(self):
        p = SMALL[0]
        rng = random.Random(41)
        stmt, wit = make_instance(p, rng)
        for m in (1, 3, 8, 32):
            trs = sessions(p, stmt, wit, m, rng)
            full = target_ranks(p, stmt, trs, model="full", truth=wit)
            yo = target_ranks(p, stmt, trs, model="y_only")
            self.assertTrue(full["consistent_with_truth"])
            for key in ("s1", "s2", "f"):
                self.assertGreaterEqual(full[key][0], yo[key][0])
            # 1 件だけでは s_2 は一意にならない
            if m == 1:
                self.assertLess(full["s2"][0], full["s2"][1])


if __name__ == "__main__":
    unittest.main()
