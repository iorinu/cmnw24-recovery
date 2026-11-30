import copy
import random
import unittest

from cmnw24_ring.table5_profile import tiny_profile
from cmnw24_ring.table5_protocol import (Prover, make_table5_instance, recover_table5,
                                          run_tiny, table5_session, verify_table5, ring_params)


class Table5RecoveryTests(unittest.TestCase):
    def test_small_d256_profile_recovers_and_rejects_bridge_tampering(self):
        result = run_tiny(tiny_profile(), seed=23)
        self.assertEqual(result["status"], "recovered")
        self.assertEqual(result["truth"], {"f": True, "s1": True, "s2": True})
        self.assertTrue(all(result["checks"].values()))

    def test_public_recover_excludes_tampered_bridge_observations(self):
        profile = tiny_profile()
        rng = random.Random(5)
        stmt, wit = make_table5_instance(profile, rng)
        p = ring_params(profile)
        prover = Prover(p, stmt.inner, wit)
        trs = [table5_session(profile, stmt, prover, rng) for _ in range(p.r0*p.r1 + 2)]
        for field, value in (("x", (stmt.x + 1) % profile.q),
                             ("y", (stmt.y + 1) % profile.q),
                             ("g", [((stmt.g[0] + 1) % profile.q)] + stmt.g[1:]),
                             ("z", [((stmt.z[0] + 1) % profile.q)] + stmt.z[1:])):
            bad = copy.copy(stmt)
            setattr(bad, field, value)
            self.assertFalse(verify_table5(profile, bad, trs[0])[0], field)
        self.assertEqual(recover_table5(profile, stmt, trs).status, "recovered")

    def test_coordinated_statement_edit_cannot_bypass_native_evaluation_vectors(self):
        profile = tiny_profile()
        rng = random.Random(17)
        stmt, wit = make_table5_instance(profile, rng)
        p = ring_params(profile)
        tr = table5_session(profile, stmt, Prover(p, stmt.inner, wit), rng)
        changed = copy.deepcopy(stmt)
        changed.inner.x0[0] = [(x + 1) % profile.q for x in changed.inner.x0[0]]
        self.assertFalse(verify_table5(profile, changed, tr)[0])

    def test_bool_coefficients_and_none_recovery_fail_closed(self):
        profile = tiny_profile()
        rng = random.Random(31)
        stmt, wit = make_table5_instance(profile, rng)
        tr = table5_session(profile, stmt, Prover(ring_params(profile), stmt.inner, wit), rng)
        changed = copy.deepcopy(stmt)
        changed.inner.x0[0][0] = True
        self.assertFalse(verify_table5(profile, changed, tr)[0])
        changed_none = copy.deepcopy(stmt)
        changed_none.inner.x0[0] = None
        self.assertFalse(verify_table5(profile, changed_none, tr)[0])
        malformed_result = recover_table5(profile, changed_none, [tr])
        self.assertEqual(malformed_result.status, "rank_deficient")
        self.assertEqual(malformed_result.rejected, [0])
        bad_tr = copy.deepcopy(tr)
        bad_tr.y1 = copy.deepcopy(tr.y1)
        bad_tr.y1[0] = True
        self.assertFalse(verify_table5(profile, stmt, bad_tr)[0])
        with self.assertRaises(ValueError):
            recover_table5(profile, None, [])
        with self.assertRaises(ValueError):
            recover_table5(profile, stmt, None)


if __name__ == "__main__":
    unittest.main()
