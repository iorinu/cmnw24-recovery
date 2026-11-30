import copy
import unittest

from tests.test_cuda_packed import has_gpu


@unittest.skipUnless(has_gpu(), "optional CUDA GPU が必要")
class Table5CudaTests(unittest.TestCase):
    def setUp(self):
        from cmnw24_ring.table5_packed import Table5PackedProtocol
        from cmnw24_ring.table5_profile import tiny_profile
        self.profile = tiny_profile()
        self.e = Table5PackedProtocol(self.profile)
        self.stmt, self.wit = self.e.make_table5_instance(23)

    def test_sparse_challenges_and_complete_public_recovery(self):
        import numpy as np
        trs = [self.e.session(self.stmt, self.wit, seed=70+i) for i in range(self.profile.K+2)]
        for tr in trs:
            self.assertEqual(self.e.verify(self.stmt, tr), (True, []))
            for challenge in (tr.c1, tr.c2):
                self.assertTrue(np.all(np.count_nonzero(challenge, axis=1) == 39))
        result = self.e.recover(self.stmt, trs)
        self.assertEqual(result.status, "recovered")
        self.assertTrue(all(result.checks.values()))
        self.assertTrue(self.e.equal(result.s1, self.wit.s1))
        self.assertTrue(self.e.equal(result.s2, self.wit.s2))
        self.assertTrue(self.e.equal(result.f, self.wit.f[:self.e.p.L]))

    def test_malformed_sparse_weight_and_tampered_observation_are_rejected(self):
        import numpy as np
        tr = self.e.session(self.stmt, self.wit, seed=9)
        bad = copy.deepcopy(tr)
        bad.c1[0, np.flatnonzero(bad.c1[0])[0]] = 2
        self.assertFalse(self.e.verify(self.stmt, bad)[0])
        trs = [self.e.session(self.stmt, self.wit, seed=100+i) for i in range(self.profile.K+2)]
        tampered = copy.deepcopy(trs[0])
        tampered.y2[0, 0] = (tampered.y2[0, 0] + 1) % self.profile.q
        result = self.e.recover(self.stmt, [tampered] + trs)
        self.assertIn(0, result.rejected)
        self.assertEqual(result.status, "recovered")

    def test_bridge_and_public_vector_binding_fail_closed(self):
        tr = self.e.session(self.stmt, self.wit, seed=10)
        altered = copy.copy(self.stmt)
        altered.table5_x = (altered.table5_x + 1) % self.profile.q
        self.assertFalse(self.e.verify(altered, tr)[0])
        altered = copy.copy(self.stmt)
        altered.x0 = altered.x0.copy()
        altered.x0[0, 0] = (altered.x0[0, 0] + 1) % self.profile.q
        self.assertFalse(self.e.verify(altered, tr)[0])

    def test_public_native_arrays_require_uint64_and_coordinated_vectors_are_rejected(self):
        import numpy as np
        tr = self.e.session(self.stmt, self.wit, seed=11)
        for field, dtype in (("x0", bool), ("x1", np.float64), ("x2", object),
                             ("A1", bool), ("z", np.float64)):
            altered = copy.copy(self.stmt)
            setattr(altered, field, getattr(altered, field).astype(dtype))
            self.assertFalse(self.e.verify(altered, tr)[0], field)
        altered = copy.deepcopy(self.stmt)
        for field in ("x0", "x1", "x2"):
            a = getattr(altered, field)
            a[0, 0] = (int(a[0, 0]) + 1) % self.profile.q
        self.assertFalse(self.e.verify(altered, tr)[0])


if __name__ == "__main__":
    unittest.main()
