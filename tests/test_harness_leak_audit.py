import copy
import unittest

from cmnw24_recovery.experiments import presets, run_scale
from cmnw24_recovery.harness_leak_audit import (
    audit_basic_seed_replay,
    audit_cuda_seed_metadata,
    find_preset_for_params,
    run_harness_audit,
)


class TestHarnessSeedReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = presets()["tiny"]
        cls.source = run_scale(
            cls.p, seed=0, extra=16, budget=None, deficient_check=False)

    def test_find_preset_for_params(self):
        self.assertEqual(find_preset_for_params(self.source["params"]), "tiny")

    def test_public_seed_replays_recovered_witness(self):
        result = audit_basic_seed_replay(self.source, self.p)
        self.assertEqual(result["conclusion"], "replayed_public_seed_to_witness")
        self.assertTrue(result["layers_match"])
        self.assertTrue(result["truth_match"])
        self.assertTrue(result["checks_match"])
        self.assertTrue(result["witness_matches_recovered"])
        self.assertTrue(result["public_relation_holds"])
        self.assertTrue(result["transcripts_reproduced"])
        self.assertFalse(result["uses_source_transcripts"])
        self.assertFalse(result["lattice_solver_used"])
        self.assertEqual(
            result["recovered_witness"]["f_sha256"],
            result["recovered_witness"]["f_sha256"].lower(),
        )

    def test_tampered_source_seed_is_detected(self):
        tampered = copy.deepcopy(self.source)
        tampered["seed"] = 1
        result = audit_basic_seed_replay(tampered, self.p)
        self.assertEqual(result["conclusion"], "replay_mismatch")

    def test_positive_run_harness_audit_has_no_cuda_metadata(self):
        result = run_harness_audit(self.source, self.p)
        self.assertTrue(result["leak"]["public_seed_replays_witness"])
        self.assertIsNone(result["cuda_seed_metadata"])
        self.assertFalse(
            result["leak"]["cuda_challenges_predictable_from_public_metadata"])

    def test_cuda_metadata_examples_are_derived_from_public_seed(self):
        source = {
            "seed": 7,
            "sessions": 4,
            "rng": {
                "instance_seed": 7,
                "session_seed_rule": "seed + 1 + session_index",
                "projection": "public uint64 seed -> random.Random(seed).randbytes",
                "generator": "random.Random",
                "numpy": "PCG64",
            },
        }
        result = audit_cuda_seed_metadata(source)
        self.assertIsNotNone(result)
        self.assertTrue(result["instance_seed_matches_source"])
        self.assertEqual(
            result["conclusion"],
            "cuda_rng_metadata_public_and_deterministic")
        self.assertEqual(
            [x["session_seed"] for x in result["example_session_seeds"]],
            [8, 9, 10])

    def test_no_cuda_metadata_returns_none(self):
        self.assertIsNone(audit_cuda_seed_metadata(self.source))


if __name__ == "__main__":
    unittest.main()
