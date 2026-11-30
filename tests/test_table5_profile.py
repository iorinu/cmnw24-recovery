import unittest
from dataclasses import replace

from cmnw24_ring.table5_profile import l25_profile, tiny_profile


class Table5ProfileTests(unittest.TestCase):
    def test_profiles_keep_scalar_and_ring_lengths_distinct(self):
        full = l25_profile()
        self.assertEqual((full.scalar_L, full.ring_L, full.capacity, full.padding, full.K),
                         (2**25, 2**17, 132000, 928, 550))
        tiny = tiny_profile()
        self.assertEqual((tiny.d, tiny.lam, tiny.challenge_weight, tiny.ring_L), (256, 192, 39, 7))

    def test_profile_rejects_invalid_delta_before_alpha_calculation(self):
        p = tiny_profile()
        for delta in (0, 1):
            with self.assertRaises(ValueError):
                replace(p, delta=delta).validate()

    def test_fixed_table5_invariants_are_enforced(self):
        p = tiny_profile()
        for values in ({"d": 255}, {"kappa": 2}, {"lam": 128}, {"challenge_weight": 38}):
            with self.assertRaises(ValueError):
                replace(p, **values).validate()


if __name__ == "__main__":
    unittest.main()
