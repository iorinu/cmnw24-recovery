"""CUDA backend の exact uint64 演算テスト（GPU 上で CPU oracle と照合）。"""

import random
import unittest
from tests.test_cuda_packed import has_gpu


@unittest.skipUnless(has_gpu(), 'optional CUDA GPU が必要')
class TestCudaBackend(unittest.TestCase):
    def test_field_mul_matches_python_for_q64_carries(self):
        from cmnw24_ring.cuda_backend import CudaBackend
        from cmnw24_ring.params import table4_params

        rng = random.Random(2026)
        for q in (table4_params(12).q, 2**64 - 59):
            backend = CudaBackend(q=q)
            pairs = [
                (q - 1, q - 1),
                (2**63 + 17, 2**63 + 29),
                (q - 2, 2**63 + 1),
                (0, q - 1),
            ]
            pairs.extend((rng.randrange(q), rng.randrange(q)) for _ in range(128))
            actual = backend.mul_mod(pairs)
            self.assertEqual(actual, [(a * b) % q for a, b in pairs])
            self.assertTrue(backend.metadata["device_name"])

    def test_ring_dot_matches_cpu_at_table_moduli(self):
        from cmnw24_ring.cuda_backend import CudaBackend
        from cmnw24_ring.params import table4_params
        from cmnw24_ring.ring import Ring

        rng = random.Random(91)
        for row in (12, 20):
            p = table4_params(row)
            cpu = Ring(p.q, p.d)
            xs = [[p.q - 1] * p.d] + [[rng.randrange(p.q) for _ in range(p.d)] for _ in range(2)]
            ys = [[p.q - 1] * p.d] + [[rng.randrange(p.q) for _ in range(p.d)] for _ in range(2)]
            with self.subTest(row=row):
                self.assertEqual(CudaBackend(p.q).dot_ring(xs, ys), cpu.dot(xs, ys))

    def test_8434_independent_products_after_kernel_changes(self):
        from cmnw24_ring.cuda_backend import CudaBackend
        rng=random.Random(8434)
        for q in (2**60-107,2**64-59):
            boundary=[0,1,2,q-1,q-2,q//2,2**(q.bit_length()-1),2**(q.bit_length()-1)-1]
            pairs=[(a,b) for a in boundary for b in boundary]
            pairs.extend((rng.randrange(q),rng.randrange(q)) for _ in range(4217-len(pairs)))
            self.assertEqual(CudaBackend(q).mul_mod(pairs),[a*b%q for a,b in pairs])


if __name__ == "__main__":
    unittest.main()
