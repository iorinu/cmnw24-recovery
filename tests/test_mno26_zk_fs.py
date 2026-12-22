"""MNO26 §1.2 mask chain の BTT22 rejection + FSwA toy 監査テスト。"""

import math
import random
import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.mno26_zk_fs import (
    ProgrammableOracle,
    Sha256Oracle,
    btt22_M_from_alpha,
    btt22_accept_probability_from_y,
    btt22_accept_probability_layers,
    compressed_proof_bits,
    compressed_prove,
    compressed_simulate,
    compressed_verify,
    decoding_audit,
    decoding_f_audit,
    exact_block_acceptance_tv,
    explicit_proof_bits,
    fs_abort_prove_linear,
    fs_abort_verify_linear,
    preset_params,
    run_audit,
)
from cmnw24_recovery.params import Params
from cmnw24_recovery.randomized_commitment import (
    BlockGaussianSampler,
    randomized_commit,
)
from cmnw24_recovery.scheme import (
    Statement,
    Witness,
    commit,
    evaluate,
    univariate_points,
)


def _instance(p: Params):
    A = random_setup(p, 0).A_list()
    if p.L == 2:
        f = [3, 1]
    else:
        f = [3, 1, 4, 1, 5, 9, 2, 6]
    t, s = commit(p, A, f)
    X = univariate_points(p, 12345 % p.q)
    stmt = Statement(A=A, t=t, X=X, u=evaluate(p, X, f))
    wit = Witness(s=s, f=f)
    return A, stmt, wit


class TestMno26ZkFs(unittest.TestCase):
    def test_btt22_accept_probability_formula(self):
        self.assertAlmostEqual(
            btt22_M_from_alpha(1.0, 0.0), math.exp(math.pi))
        # shift=0 では rho(z)/rho(y)=1 なので受理確率は 1/M。
        self.assertAlmostEqual(
            btt22_accept_probability_from_y([0, 1], [0, 0], 10.0, 2.0),
            0.5)
        # y=-shift/2 なら ||y||=||z|| なので ratio=1。
        self.assertAlmostEqual(
            btt22_accept_probability_from_y([-3], [6], 10.0, 2.0),
            0.5)
        # 全層 joint は各層の 1/M の積（c=0）。
        acc = btt22_accept_probability_layers(
            [[0], [0]], [[1], [2]], 0, 10.0, 2.0)
        self.assertAlmostEqual(acc, 0.25)
        with self.assertRaises(ValueError):
            btt22_accept_probability_from_y([0], [0], 0.0, 2.0)
        with self.assertRaises(ValueError):
            btt22_M_from_alpha(-1.0, 0.0)

    def test_fs_abort_linear_proof_and_tamper(self):
        p = preset_params("tiny0")
        A, stmt, wit = _instance(p)
        oracle = Sha256Oracle()
        proof = fs_abort_prove_linear(
            p, A, stmt.t, wit.s[0], 100.0, random.Random(1),
            oracle=oracle, challenge_bits=1, M=2.0, norm_bound=400)
        ok, reason = fs_abort_verify_linear(
            p, A, stmt.t, proof, oracle=oracle, challenge_bits=1,
            norm_bound=400)
        self.assertTrue(ok, reason)
        # 1-bit challenge では改竄が偶然通る場合もあるため、必ず落ちる
        # 差分を探す。norm 上限超過は challenge に関係なく落ちる。
        bad_norm = {"W": list(proof["W"]), "u": list(proof["u"])}
        bad_norm["u"][0] = 10 ** 6
        self.assertFalse(fs_abort_verify_linear(
            p, A, stmt.t, bad_norm, oracle=oracle,
            challenge_bits=1, norm_bound=400)[0])
        rejected = False
        for delta in range(1, p.q):
            bad_u = {"W": list(proof["W"]), "u": list(proof["u"])}
            bad_u["u"][0] += delta
            if not fs_abort_verify_linear(
                    p, A, stmt.t, bad_u, oracle=oracle,
                    challenge_bits=1, norm_bound=400)[0]:
                rejected = True
                break
        self.assertTrue(rejected)
        # norm_bound=None ではノルム検査を省略する。
        ok_none, reason = fs_abort_verify_linear(
            p, A, stmt.t, proof, oracle=oracle, challenge_bits=1)
        self.assertTrue(ok_none, reason)

    def test_compressed_prove_verify_and_simulator(self):
        p = preset_params("tiny0")
        A, stmt, wit = _instance(p)
        oracle = Sha256Oracle()
        proof = compressed_prove(
            p, A, stmt, wit, 10.0, 100.0, random.Random(2),
            M_outer=10.0, M_inner=2.0, challenge_bits=1,
            inner_norm_bound=400, oracle=oracle)
        ok, reason = compressed_verify(
            p, A, stmt, proof, challenge_bits=1,
            inner_norm_bound=400, oracle=oracle)
        self.assertTrue(ok, reason)
        self.assertGreater(compressed_proof_bits(p, proof), 0)
        # z_j は公開 proof の検証に使われない（監査用フィールドだけ）。
        public = {"w": proof["w"], "inner": proof["inner"]}
        ok, reason = compressed_verify(
            p, A, stmt, public, challenge_bits=1,
            inner_norm_bound=400, oracle=oracle)
        self.assertTrue(ok, reason)
        bad_norm = {"w": proof["w"], "inner": {
            "W": list(proof["inner"]["W"]),
            "u": list(proof["inner"]["u"]),
        }}
        bad_norm["inner"]["u"][0] = 10 ** 6
        self.assertFalse(compressed_verify(
            p, A, stmt, bad_norm, challenge_bits=1,
            inner_norm_bound=400, oracle=oracle)[0])
        rejected = False
        for delta in range(1, p.q):
            bad_u = {"w": proof["w"], "inner": {
                "W": list(proof["inner"]["W"]),
                "u": list(proof["inner"]["u"]),
            }}
            bad_u["inner"]["u"][0] += delta
            if not compressed_verify(
                    p, A, stmt, bad_u, challenge_bits=1,
                    inner_norm_bound=400, oracle=oracle)[0]:
                rejected = True
                break
        self.assertTrue(rejected)

        simp = ProgrammableOracle()
        sim = compressed_simulate(
            p, A, stmt, 10.0, 100.0, random.Random(3),
            challenge_bits=1, inner_norm_bound=400, oracle=simp)
        ok, reason = compressed_verify(
            p, A, stmt, sim, challenge_bits=1,
            inner_norm_bound=400, oracle=simp)
        self.assertTrue(ok, reason)

    def test_compressed_proof_size_and_multibit_challenge(self):
        p = preset_params("tiny_alpha1")
        A, stmt, wit = _instance(p)
        oracle = Sha256Oracle()
        proof = compressed_prove(
            p, A, stmt, wit, 10.0, 100.0, random.Random(4),
            M_outer=10.0, M_inner=2.0, challenge_bits=2,
            inner_norm_bound=400, oracle=oracle)
        ok, reason = compressed_verify(
            p, A, stmt, proof, challenge_bits=2,
            inner_norm_bound=400, oracle=oracle)
        self.assertTrue(ok, reason)
        compressed_bits = compressed_proof_bits(p, proof)
        explicit_bits = explicit_proof_bits(
            p, proof["z_layers_audit_only"], proof["w"])
        self.assertLess(compressed_bits, explicit_bits)
        # challenge_bits>1 でも全層 acceptance は c>=0 の整数を受け付ける。
        acc = btt22_accept_probability_layers(
            [[0, 1], [1, 0]], [[2, 1], [1, 2]], 3, 10.0, 10.0)
        self.assertGreaterEqual(acc, 0.0)
        self.assertLessEqual(acc, 1.0)

    def test_exact_block_acceptance_tv_tradeoff(self):
        p = preset_params("tiny0")
        sampler = BlockGaussianSampler(p, 10.0)
        rows = [exact_block_acceptance_tv(
            sampler, 1, [6], 10.0, M) for M in (1.0, 2.0, 10.0, 100.0)]
        for row in rows:
            self.assertGreater(row["acceptance_rate"], 0.0)
            self.assertLessEqual(row["acceptance_rate"], 1.0)
            self.assertGreaterEqual(row["tv_accepted_vs_target"], 0.0)
            self.assertLessEqual(row["tv_accepted_vs_target"], 1.0)
            self.assertAlmostEqual(row["target_mass_enumerated"], 1.0, places=6)
        self.assertGreater(
            rows[0]["tv_accepted_vs_target"],
            rows[-1]["tv_accepted_vs_target"])
        self.assertGreater(
            rows[0]["acceptance_rate"], rows[-1]["acceptance_rate"])
        with self.assertRaises(ValueError):
            exact_block_acceptance_tv(sampler, 1, [6, 0], 10.0, 2.0)
        with self.assertRaises(ValueError):
            exact_block_acceptance_tv(sampler, 1, [6], 10.0, 0.5)

    def test_decoding_audit_deterministic_and_randomized(self):
        p = preset_params("tiny0")
        A, stmt, wit = _instance(p)
        dec = decoding_audit(p, A, stmt.t, wit.s[0], 10.0, 15)
        self.assertTrue(dec["true_witness_found"])
        self.assertGreater(dec["candidates"], 1)
        self.assertGreater(dec["true_witness_probability"], 0.0)
        self.assertLess(dec["true_witness_probability"], 1.0)
        self.assertLess(dec["top_probability"], 1.0)

        t_r, s_r = randomized_commit(
            p, A, wit.f, 10.0, random.Random(0), mode="all")
        dec_r = decoding_audit(p, A, t_r, s_r[0], 10.0, 15)
        self.assertTrue(dec_r["true_witness_found"])
        self.assertGreater(dec_r["candidates"], 1)
        self.assertLess(dec_r["true_witness_probability"], 1.0)

        dec_f = decoding_f_audit(p, A, t_r, wit.f, 10.0, 15)
        self.assertTrue(dec_f["true_f_found"])
        self.assertGreater(dec_f["f_candidates"], 1)
        self.assertLess(dec_f["top_probability"], 1.0)
        self.assertLess(dec_f["true_f_probability"], 1.0)

        # 状態数上限を超えると黙って打ち切らず ValueError。
        with self.assertRaises(ValueError):
            decoding_audit(p, A, stmt.t, wit.s[0], 10.0, 2000)

    def test_run_audit_tiny0(self):
        p = preset_params("tiny0")
        res = run_audit(
            p, sessions=2, seed=0, a_seed=0, message_seed=0,
            sigma_outer=10.0, sigma_inner=100.0,
            M_outer=10.0, M_inner=2.0, decoding_norm_bound=15)
        self.assertEqual(res["status"], "toy_btt22_fs_audit")
        self.assertTrue(res["proofs"]["all_verified"])
        self.assertTrue(res["hiding"]["simulator_verified"])
        self.assertGreater(res["proofs"]["compressed_bits_mean"], 0)
        self.assertGreater(len(res["exact_block_acceptance"]), 0)
        for row in res["exact_block_acceptance"]:
            self.assertNotIn("error", row)
        det = res["decoding"]["deterministic_f_enumeration"]
        self.assertTrue(det["true_f_found"])
        self.assertGreaterEqual(det["matches"], 1)
        rand = res["decoding"]["randomized_t_short_preimage"]
        self.assertIn("true_witness_found", rand)
        fp = res["decoding"]["f_posterior"]
        self.assertIn("randomized_t", fp)
        self.assertTrue(fp["randomized_t"]["true_f_found"])
        self.assertGreater(fp["randomized_t"]["f_candidates"], 1)

    def test_presets_and_input_errors(self):
        self.assertEqual(preset_params("tiny_alpha1").alpha, 1)
        self.assertEqual(preset_params("tiny0").ell, 0)
        with self.assertRaises(ValueError):
            preset_params("unknown")
        p = preset_params("tiny0")
        A, stmt, wit = _instance(p)
        with self.assertRaises(RuntimeError):
            compressed_prove(
                p, A, stmt, wit, 10.0, 100.0, random.Random(0),
                M_outer=1.0, challenge_bits=1,
                inner_norm_bound=1, max_attempts=1)
        with self.assertRaises(ValueError):
            fs_abort_prove_linear(
                p, A, [0], [0], 10.0, random.Random(0), M=1.0)


if __name__ == "__main__":
    unittest.main()
