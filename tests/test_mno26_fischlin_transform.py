import copy
import unittest

from cmnw24_recovery.mno26_fischlin_transform import (
    _increment_k,
    _parse_k,
    preset_params,
    prove,
    run_transform_audit,
    verify_proof,
)
from cmnw24_recovery.scheme import make_instance
import random


class TestFischlinTransform(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = preset_params()["toy_r2_k1_l2"]
        cls.result = run_transform_audit(
            cls.p, t=16, k=[64, 64], h_bits=8, seed=20261213)

    def test_valid_proof_recovers_full_witness(self):
        proof = self.result["proof"]
        self.assertTrue(proof["valid"])
        self.assertEqual(proof["reason"], "ok")
        self.assertEqual(self.result["recovery"]["status"], "full_witness_recovered")
        self.assertEqual(self.result["recovery"]["recovered_layers"], [0, 1, 2])
        self.assertTrue(self.result["recovery"]["public_relation_holds"])
        self.assertTrue(self.result["truth_check"]["full_witness_matches_truth"])
        self.assertTrue(self.result["truth_check"]["f_matches_truth"])

    def test_proof_contains_t_transcripts_with_indices(self):
        proof = self.result["proof"]
        self.assertEqual(proof["t"], 16)
        self.assertEqual(len(proof["tries_per_transcript"]), 16)
        self.assertGreaterEqual(proof["tries_total"], 16)
        self.assertEqual(len(proof["fingerprint_sha256"]), 64)

    def test_recovery_can_run_without_truth(self):
        result = run_transform_audit(
            self.p, t=16, k=[64, 64], h_bits=8, seed=20261213,
            check_truth=False)
        self.assertEqual(result["recovery"]["status"], "full_witness_recovered")
        self.assertIsNone(result["truth_check"])

    def test_tampered_transcript_is_rejected(self):
        rng = random.Random(7)
        stmt, wit = make_instance(self.p, rng)
        proof = prove(self.p, stmt, wit, t=2, k=[64, 64], h_bits=3)
        self.assertTrue(verify_proof(self.p, stmt, proof)[0])
        tampered = copy.deepcopy(proof)
        tampered["proof"][0]["tr"].y[0][0] = (tampered["proof"][0]["tr"].y[0][0] + 1) % self.p.q
        ok, reason = verify_proof(self.p, stmt, tampered)
        self.assertFalse(ok)
        self.assertTrue("F_" in reason or "base verify failed" in reason)

    def test_tampered_index_is_rejected(self):
        rng = random.Random(7)
        stmt, wit = make_instance(self.p, rng)
        proof = prove(self.p, stmt, wit, t=2, k=[64, 64], h_bits=3)
        tampered = copy.deepcopy(proof)
        tampered["proof"][0]["j"][0] = 2 if tampered["proof"][0]["j"][0] == 1 else 1
        ok, reason = verify_proof(self.p, stmt, tampered)
        self.assertFalse(ok)
        self.assertTrue("F_1 mismatch" in reason or "H mismatch" in reason)

    def test_h_difficulty_mismatch_is_rejected(self):
        rng = random.Random(7)
        stmt, wit = make_instance(self.p, rng)
        proof = prove(self.p, stmt, wit, t=2, k=[64, 64], h_bits=3)
        tampered = copy.deepcopy(proof)
        tampered["h_bits"] += 1
        ok, reason = verify_proof(self.p, stmt, tampered)
        self.assertFalse(ok)
        self.assertIn("H mismatch", reason)

    def test_increment_k_lexicographic(self):
        self.assertEqual(_increment_k([1, 1], [2, 3]), [1, 2])
        self.assertEqual(_increment_k([1, 3], [2, 3]), [2, 1])
        self.assertIsNone(_increment_k([2, 3], [2, 3]))
        self.assertEqual(_parse_k("8", 2), [8, 8])
        self.assertEqual(_parse_k("8,9", 2), [8, 9])


if __name__ == "__main__":
    unittest.main()
