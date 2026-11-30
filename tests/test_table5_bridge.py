import unittest

from cmnw24_ring.table5_profile import tiny_profile
from cmnw24_ring.table5_bridge import bridge, check_public_bridge


class Table5BridgeTests(unittest.TestCase):
    def test_canonical_block_evaluation_matches_scalar_horner(self):
        p = tiny_profile()
        coeffs = [i * 13 % p.q for i in range(p.scalar_L)]
        for x in (0, 1, p.q - 1):
            with self.subTest(x=x):
                g, z, y = bridge(p, coeffs, x)
                expected = 0
                for a in reversed(coeffs):
                    expected = (expected * x + a) % p.q
                self.assertEqual(y, expected)
                self.assertTrue(check_public_bridge(p, x, y, g, z))

    def test_rejects_noncanonical_public_values(self):
        p = tiny_profile()
        with self.assertRaises(ValueError):
            bridge(p, [0] * p.scalar_L, True)


if __name__ == "__main__":
    unittest.main()
