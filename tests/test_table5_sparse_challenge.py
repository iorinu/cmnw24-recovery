import random
import unittest
from dataclasses import replace

from cmnw24_ring.table5_profile import tiny_profile
from cmnw24_ring.table5_sparse import sample_sparse_challenge, validate_sparse_challenge


class SparseChallengeTests(unittest.TestCase):
    def test_exact_weight_and_sign_encoding(self):
        p = tiny_profile()
        a = sample_sparse_challenge(p, random.Random(17))
        self.assertTrue(validate_sparse_challenge(p, a))
        self.assertEqual(sum(x != 0 for x in a), 39)
        self.assertTrue(set(a) <= {0, 1, p.q - 1})

    def test_rejects_wrong_weight_and_nonternary(self):
        p = tiny_profile()
        a = [0] * p.d
        self.assertFalse(validate_sparse_challenge(p, a))
        a[:39] = [1] * 39
        a[0] = 2
        self.assertFalse(validate_sparse_challenge(p, a))

    def test_invalid_profile_cannot_change_exact_weight_requirement(self):
        p = replace(tiny_profile(), challenge_weight=0)
        with self.assertRaises(ValueError):
            sample_sparse_challenge(p, random.Random(1))
        self.assertFalse(validate_sparse_challenge(p, [0] * p.d))


if __name__ == "__main__":
    unittest.main()
