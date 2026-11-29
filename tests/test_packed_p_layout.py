"""明示 P の物理配置（C/Fortran 順序・stride）に依存せず、論理要素どおり扱うことの回帰テスト。

RawKernel と cupy.asarray は C 連続を前提に生のメモリを読む。非 C 連続の P をそのまま渡すと、
論理値と別の P を計算・受理し得るため、p_array は論理 C 順で (lam, W) にした後 C 連続化する。
"""
import copy
import importlib.util
import unittest
from types import SimpleNamespace

from tests.test_cuda_packed import has_gpu


def has_numpy():
    return importlib.util.find_spec('numpy') is not None


def tiny():
    from cmnw24_ring.params import tiny_presets
    return tiny_presets()['tiny-d4']


def honest_P(p, seed=5):
    """seed 由来の正規 P（形状 (lam, W)・C 連続）。"""
    from cmnw24_ring.packed import projection
    W = p.r2*p.n*p.alpha*p.d
    return projection(seed, p.lam*W).reshape(p.lam, W)


def same_bytes_other_logic(P):
    """物理バイト列は P と同一だが、Fortran 順序で解釈するため論理値が異なる配列。"""
    import numpy as np
    return np.ndarray(P.shape, dtype=np.uint8, buffer=P.tobytes(), order='F')


@unittest.skipUnless(has_numpy(), 'numpy が必要')
class ExplicitPLayoutHost(unittest.TestCase):
    """GPU を使わず p_array 本体を実際の非 C 連続配列で呼ぶ。"""

    def setUp(self):
        from cmnw24_ring.packed import PackedProtocol
        self.p = tiny()
        # p_array は self.p しか参照しないので、CUDA を初期化しない最小の self で呼ぶ。
        self.p_array = lambda P, p_seed=None: PackedProtocol.p_array(
            SimpleNamespace(p=self.p), SimpleNamespace(p_seed=p_seed, P=P))
        self.P = honest_P(self.p)

    def assert_logical(self, got, expected):
        import numpy as np
        self.assertEqual(got.shape, expected.shape)
        self.assertEqual(got.dtype, np.uint8)
        self.assertTrue(got.flags.c_contiguous)
        np.testing.assert_array_equal(got, expected)
        # C 連続なので物理バイト列 = 論理要素の C 順序並び。
        self.assertEqual(got.tobytes(), np.ascontiguousarray(expected).tobytes())

    def test_fortran_order_is_normalized_to_same_logical_P(self):
        import numpy as np
        F = np.asfortranarray(self.P)
        self.assertFalse(F.flags.c_contiguous)
        self.assert_logical(self.p_array(F), self.P)

    def test_strided_view_is_normalized(self):
        import numpy as np
        wide = np.zeros((self.p.lam, 2*self.P.shape[1]), dtype=np.uint8)
        wide[:, ::2] = self.P
        view = wide[:, ::2]
        self.assertFalse(view.flags.c_contiguous)
        self.assert_logical(self.p_array(view), self.P)
        rev = self.P[::-1][::-1]
        self.assert_logical(self.p_array(rev), self.P)

    def test_same_physical_bytes_different_logical_P_is_kept_distinct(self):
        import numpy as np
        Q = same_bytes_other_logic(self.P)
        self.assertFalse(np.array_equal(Q, self.P))
        got = self.p_array(Q)
        self.assert_logical(got, Q)
        self.assertNotEqual(got.tobytes(), self.P.tobytes())

    def test_flat_and_lam_by_W_shapes_are_accepted(self):
        import numpy as np
        self.assert_logical(self.p_array(self.P.reshape(-1)), self.P)
        self.assert_logical(self.p_array(self.P), self.P)
        # 1 次元でも非連続 view は論理要素どおり。
        flat = np.zeros(2*self.P.size, dtype=np.uint8)
        flat[::2] = self.P.reshape(-1)
        self.assert_logical(self.p_array(flat[::2]), self.P)

    def test_other_shapes_with_same_size_are_accepted_in_logical_C_order(self):
        import numpy as np
        # 従来互換：同一 size なら任意形状を受理し、論理 C 順で (lam, W) に並べる。
        grid = self.P.reshape(self.p.lam, -1, self.p.d)
        cases = [self.P.T, np.asfortranarray(self.P.T), grid, np.asfortranarray(grid),
                 grid.transpose(2, 0, 1), self.P.reshape(1, -1), self.P.reshape(-1, 1),
                 self.P.reshape(-1, 8)[:, ::-1], self.P.T[::-1]]
        for a in cases:
            with self.subTest(shape=a.shape, c=a.flags.c_contiguous):
                # 期待値は配列の論理要素を C 順に並べたもの（物理配置には依存しない）。
                expected = np.array(a.tolist(), dtype=np.uint8).reshape(self.p.lam, -1)
                self.assert_logical(self.p_array(a), expected)

    def test_wrong_size_dtype_and_range_still_rejected(self):
        import numpy as np
        F = np.asfortranarray(self.P)
        out = F.copy(order='F'); out[0, 1] = 3
        for bad in (self.P.reshape(-1)[:-1], self.P.astype(np.int64), self.P.astype(np.uint16),
                    np.asfortranarray(self.P.astype(np.int64)), out, b'\x00'*self.P.size):
            with self.subTest(bad=type(bad).__name__), self.assertRaises(ValueError):
                self.p_array(bad)

    def test_seed_path_unchanged(self):
        import numpy as np
        np.testing.assert_array_equal(self.p_array(None, p_seed=5), self.P)
        with self.assertRaises(ValueError):
            self.p_array(self.P, p_seed=5)


@unittest.skipUnless(has_gpu(), 'optional CUDA GPU が必要')
class ExplicitPLayoutGPU(unittest.TestCase):
    """GPU 上の検証者が論理 P どおりに受理・拒否すること。"""

    def setUp(self):
        from cmnw24_ring.packed import PackedProtocol
        self.e = PackedProtocol(tiny())
        self.stmt, self.wit = self.e.make_instance(3)
        self.tr = self.e.session(self.stmt, self.wit, seed=1)
        self.P = self.e.p_array(self.tr)
        self.assertEqual(self.e.verify(self.stmt, self.tr), (True, []))

    def explicit(self, P):
        bad = copy.deepcopy(self.tr)
        bad.p_seed, bad.P = None, P
        return bad

    def test_fortran_order_same_P_is_accepted_and_replayed(self):
        import numpy as np
        tr = self.explicit(np.asfortranarray(self.P))
        self.assertEqual(self.e.verify(self.stmt, tr), (True, []))
        replay = self.e.session(self.stmt, self.wit, fixed=tr)
        self.assertTrue(self.e.same_transcript(replay, tr))
        self.assertTrue(self.e.same_transcript(replay, self.tr))

    def test_same_bytes_different_logical_P_is_rejected(self):
        import numpy as np
        Q = same_bytes_other_logic(self.P)
        self.assertFalse(np.array_equal(Q, self.P))
        self.assertFalse(self.e.verify(self.stmt, self.explicit(Q))[0])
        # 論理的に同じ Q を C 連続で渡した場合と判定が一致する。
        self.assertFalse(self.e.verify(self.stmt, self.explicit(np.ascontiguousarray(Q)))[0])


if __name__ == '__main__':
    unittest.main()
