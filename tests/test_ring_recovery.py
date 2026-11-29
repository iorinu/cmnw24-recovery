"""Appendix A 方式で、同じ秘密に対する反復セッションから公開情報だけで witness を復元するテスト。"""

import copy
import inspect
import random
import unittest

from cmnw24_ring.oracle import linear_model_analysis
from cmnw24_ring.params import tiny_presets
from cmnw24_ring.recovery import recover
from cmnw24_ring.scheme import Prover, make_instance, run_session

def params():
    # 読み込み時ではなく各テストの実行時に評価する（RED を各テスト単位で観測するため）
    return list(tiny_presets().values())


def observe(p, seed, m):
    rng = random.Random(seed)
    stmt, wit = make_instance(p, rng)
    prover = Prover(p, stmt, wit)
    return stmt, wit, [run_session(p, stmt, prover, rng) for _ in range(m)]


class TestRecovery(unittest.TestCase):
    def test_signature_public_only(self):
        # recover が受け取るのはパラメータ・ステートメント・トランスクリプトだけ
        self.assertEqual(list(inspect.signature(recover).parameters), ["p", "stmt", "transcripts"])

    def test_recovers_exact_witness_at_r0r1(self):
        for p in params():
            for seed in range(3):
                with self.subTest(p=p.label, seed=seed):
                    K = p.r0 * p.r1
                    stmt, wit, trs = observe(p, seed, K)
                    res = recover(p, stmt, trs)
                    self.assertEqual(res.status, "recovered")
                    self.assertEqual(res.f, wit.f[: p.L])
                    self.assertEqual(res.s1, wit.s1)
                    self.assertEqual(res.s2, wit.s2)
                    self.assertTrue(all(res.checks.values()), res.checks)

    def test_rank_deficient_below_r0r1(self):
        # r0 r1 - 1 件では y2 の方程式が m·d 行 < r0 r1·d 列なので s2 は一意に決まらない。
        # witness（f）は返さず、s1 だけは r0 件以上あるので正解と一致する
        for p in params():
            with self.subTest(p=p.label):
                K = p.r0 * p.r1
                stmt, wit, trs = observe(p, 7, K - 1)
                res = recover(p, stmt, trs)
                self.assertEqual(res.status, "rank_deficient")
                self.assertIsNone(res.f)
                self.assertIsNone(res.s2)
                self.assertEqual(res.s1, wit.s1)
                self.assertEqual(res.layers["s2"]["status"], "rank_deficient")

    def test_s1_undetermined_below_r0(self):
        for p in params():
            with self.subTest(p=p.label):
                stmt, wit, trs = observe(p, 8, p.r0 - 1)
                res = recover(p, stmt, trs)
                self.assertEqual(res.status, "rank_deficient")
                self.assertIsNone(res.s1)
                self.assertEqual(res.layers["s1"]["status"], "rank_deficient")

    def test_tampered_transcripts_excluded(self):
        for p in params():
            with self.subTest(p=p.label):
                K = p.r0 * p.r1
                stmt, wit, trs = observe(p, 9, K)
                bad = copy.deepcopy(trs[0])
                bad.y2[0] = [(bad.y2[0][0] + 1) % p.q] + bad.y2[0][1:]
                res = recover(p, stmt, [bad] + trs)
                self.assertEqual(res.rejected, [0])
                self.assertEqual(res.status, "recovered")
                self.assertEqual(res.f, wit.f[: p.L])
                # 改ざん版だけを残して 1 件減らすと不足になる
                res2 = recover(p, stmt, [bad] + trs[1:])
                self.assertEqual(res2.status, "rank_deficient")

    def test_repeated_identical_challenges_add_nothing(self):
        # 同じチャレンジの反復（Fiat–Shamir で同じ入力を繰り返す状況に相当）では情報が増えない
        p = params()[0]
        rng = random.Random(12)
        stmt, wit = make_instance(p, rng)
        prover = Prover(p, stmt, wit)
        tr = run_session(p, stmt, prover, rng)
        res = recover(p, stmt, [copy.deepcopy(tr) for _ in range(p.r0 * p.r1 + 3)])
        self.assertEqual(res.status, "rank_deficient")
        self.assertIsNone(res.s1)


class TestLinearModel(unittest.TestCase):
    def test_full_model_at_least_y_only(self):
        # 公開されたすべての線形関係（t, A2 関係, v0, y1, v1, p, γ, y2）を使う密モデルのランクは
        # y2 だけのモデル以上。y2 だけのモデルで f が決まるのは m ≥ r0 r1 のときに限る（計数）
        p = params()[0]
        K = p.r0 * p.r1
        stmt, wit, trs = observe(p, 13, K)
        for m in range(0, K + 1):
            with self.subTest(m=m):
                full = linear_model_analysis(p, stmt, trs[:m], "full")
                yo = linear_model_analysis(p, stmt, trs[:m], "y_only")
                self.assertGreaterEqual(full["rank"], yo["rank"])
                self.assertLessEqual(full["f_undetermined_dim"], yo["f_undetermined_dim"])
                self.assertEqual(yo["f_undetermined_dim"] == 0, m >= K)
        # 観測 0 件でも t・A2 関係・v0 から決まる部分はあるが、f 全体は決まらない
        self.assertGreater(linear_model_analysis(p, stmt, [], "full")["f_undetermined_dim"], 0)


if __name__ == "__main__":
    unittest.main()
