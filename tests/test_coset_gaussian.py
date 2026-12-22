"""非 toy の gadget 剰余類 Gaussian sampler のテスト。"""

import math
import random
import unittest
from collections import Counter

from cmnw24_recovery.coset_gaussian import CosetGaussianSampler
from cmnw24_recovery.kron import gadget
from cmnw24_recovery.params import Params


def _exact_block_distribution(q, delta, alpha, sigma, u, bound=10):
    weights = {}
    ranges = range(-bound, bound + 1)
    if alpha == 3:
        for y0 in ranges:
            for y1 in ranges:
                for y2 in ranges:
                    y = (y0, y1, y2)
                    if sum(pow(delta, i) * y[i] for i in range(3)) % q == u:
                        w = math.exp(-math.pi * sum((x / sigma) ** 2 for x in y))
                        weights[y] = w
    else:
        raise ValueError("test helper supports alpha=3 only")
    total = sum(weights.values())
    return {k: v / total for k, v in weights.items()}


class TestCosetGaussianSampler(unittest.TestCase):
    def test_small_block_matches_exact_distribution(self):
        q, delta, alpha, sigma, u = 7, 2, 3, 2.0, 3
        sampler = CosetGaussianSampler(q, delta, alpha, sigma)
        rng = random.Random(42)
        n = 3000
        cnt = Counter(tuple(sampler.sample_block(u, rng)) for _ in range(n))
        for y in cnt:
            self.assertEqual(sum(pow(delta, i) * y[i] for i in range(alpha)) % q, u)
        exact = _exact_block_distribution(q, delta, alpha, sigma, u)
        keys = set(exact) | set(cnt)
        tv = sum(abs(cnt.get(k, 0) / n - exact.get(k, 0.0)) for k in keys) / 2
        self.assertLess(tv, 0.05)

    def test_g_inv_rand_field_layouts(self):
        p = Params(q=31, n=2, r=2, kappa=1, tau=1, ell=1, delta=4, beta=1)
        sampler = CosetGaussianSampler(
            p.q, p.delta, p.alpha, 4.0, n=p.n, layout="block")
        rng = random.Random(3)
        u = [rng.randrange(p.q) for _ in range(4)]
        y = sampler.g_inv_rand(u, rng)
        self.assertEqual(len(y), len(u) * p.alpha)
        self.assertEqual(
            gadget(y, p.n, p.alpha, p.delta, p.q, "block"), u)
        p_global = Params(q=31, n=2, r=2, kappa=1, tau=1, ell=1, delta=4,
                          beta=1, gadget_layout="global")
        sampler_g = CosetGaussianSampler(
            p.q, p.delta, p.alpha, 4.0, n=p.n, layout="global")
        y_g = sampler_g.g_inv_rand(u, rng)
        self.assertEqual(
            gadget(y_g, p.n, p.alpha, p.delta, p.q, "global"), u)

    def test_non_toy_q60_alpha3_and_q64_alpha4(self):
        rng = random.Random(0)
        q60 = 2**60 - 107
        s3 = CosetGaussianSampler(q60, 2**20, 3, 2**20)
        for _ in range(30):
            u = rng.randrange(q60)
            y = s3.sample_block(u, rng)
            self.assertEqual(
                sum((2**20) ** i * y[i] for i in range(3)) % q60, u)
        q64 = 2**64 - 59
        s4 = CosetGaussianSampler(q64, 2**16, 4, 2**16)
        for _ in range(10):
            u = rng.randrange(q64)
            y = s4.sample_block(u, rng)
            self.assertEqual(
                sum((2**16) ** i * y[i] for i in range(4)) % q64, u)

    def test_validation(self):
        with self.assertRaises(ValueError):
            CosetGaussianSampler(7, 2, 3, 0.0)
        with self.assertRaises(ValueError):
            CosetGaussianSampler(7, 2, 1, 2.0)
        with self.assertRaises(ValueError):
            CosetGaussianSampler(7, 1, 3, 2.0)
        s = CosetGaussianSampler(7, 2, 3, 2.0)
        with self.assertRaises(ValueError):
            s.sample_block(-1, random.Random(0))
        with self.assertRaises(ValueError):
            s.sample_block(7, random.Random(0))


if __name__ == "__main__":
    unittest.main()
