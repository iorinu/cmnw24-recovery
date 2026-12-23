"""MNO26 §1.2 HVZK 評価プロトコルを CMNW24 の実 opening proof に結合した候補実装のテスト。

目的: 一様マスク h / G^{-1}_rand chain / w / z_j=y_j+c s_j / FSwA+BTT22 /
z_j を送らず実 opening proof で w+c t の opening を示す、を実装し、
hiding（評価 transcript から witness が出なくなる）が達成できそうか調べる。
commitment は §4 どおり決定的のまま。
"""

import random
import unittest

from cmnw24_recovery.params import Params
from cmnw24_recovery.scheme import make_instance, open_check, relation_holds
from cmnw24_recovery.mno26_zk_eval import (
    derive_masked_instance,
    zk_eval_prove,
    zk_eval_verify,
    zk_eval_simulate,
    leak_estimation_audit,
    completeness_audit,
)


def toy31():
    return Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)


class DeriveTests(unittest.TestCase):
    def test_derived_instance_is_valid_opening(self):
        """s''=y+c s, f''=h+c f, t''=w+c t, u''=eval(h)+c u が有効な opening になる。"""
        p = toy31()
        rng = random.Random(0)
        stmt, wit = make_instance(p, rng, x=3)
        proof = zk_eval_prove(p, stmt, wit, sigma=6.0, rng=rng, M=10.0, challenge_bits=1)
        d = derive_masked_instance(p, stmt, wit, proof)
        # 派生 statement/witness は拡大した beta の下で CMNW の関係 R を満たす
        self.assertTrue(relation_holds(d["p_open"], d["stmt"], d["wit"]))
        self.assertTrue(open_check(d["p_open"], stmt.A, d["stmt"].t, d["wit"].f, d["wit"].s))


class CompletenessTests(unittest.TestCase):
    def test_honest_proof_verifies(self):
        p = toy31()
        rng = random.Random(1)
        stmt, wit = make_instance(p, rng, x=5)
        proof = zk_eval_prove(p, stmt, wit, sigma=6.0, rng=rng, M=10.0, challenge_bits=1)
        ok, reason = zk_eval_verify(p, stmt, proof)
        self.assertTrue(ok, reason)

    def test_tampered_w_rejected(self):
        p = toy31()
        rng = random.Random(2)
        stmt, wit = make_instance(p, rng, x=5)
        proof = zk_eval_prove(p, stmt, wit, sigma=6.0, rng=rng, M=10.0, challenge_bits=1)
        proof["w"] = [(proof["w"][0] + 1) % p.q] + proof["w"][1:]
        ok, _ = zk_eval_verify(p, stmt, proof)
        self.assertFalse(ok)

    def test_completeness_audit_all_accept(self):
        p = toy31()
        res = completeness_audit(p, sigma=6.0, M=10.0, sessions=8, seed=3, challenge_bits=1)
        self.assertEqual(res["accepted"], res["sessions"])


class SimulatorTests(unittest.TestCase):
    def test_simulated_proof_verifies(self):
        """witness を使わない simulator の proof も受理される（ZK 方向）。"""
        p = toy31()
        rng = random.Random(4)
        stmt, wit = make_instance(p, rng, x=7)
        sim = zk_eval_simulate(p, stmt, sigma=6.0, rng=rng, challenge_bits=1)
        ok, reason = zk_eval_verify(p, stmt, sim)
        self.assertTrue(ok, reason)


class LeakTests(unittest.TestCase):
    def test_leak_audit_structure(self):
        """pessimistic に z_0 を全開示したときの s_0 推定誤差を返す。"""
        p = toy31()
        res = leak_estimation_audit(p, sigma=6.0, M=10.0, sessions=40, seed=5, challenge_bits=1)
        self.assertIn("estimate_error", res)
        self.assertIn("no_reject_error", res)
        self.assertGreaterEqual(res["estimate_error"], 0)


if __name__ == "__main__":
    unittest.main()
