"""Table5-inspired の sparse challenge / scalar bridge 付き packed CUDA 経路。"""
from __future__ import annotations

import numpy as np

from .packed import PackedProtocol
from .scheme import eval_vectors
from .table5_bridge import check_public_bridge


class Table5PackedProtocol(PackedProtocol):
    """Appendix A の exact kernel を再利用し、公開 bridge gate を追加する。"""

    def __init__(self, profile, tile=128, notify=None):
        profile.validate()
        from .table5_protocol import ring_params
        self.profile = profile
        super().__init__(ring_params(profile), tile=tile, notify=notify)

    def sample_challenge(self, count, rng):
        p = self.profile
        out = np.zeros((count, p.d), dtype=np.uint64)
        for row in range(count):
            positions = rng.choice(p.d, size=p.challenge_weight, replace=False)
            signs = rng.integers(0, 2, size=p.challenge_weight, dtype=np.uint8)
            out[row, positions] = np.where(signs == 0, np.uint64(1), np.uint64(p.q - 1))
        return out

    def make_table5_instance(self, seed):
        """packed witness を維持し、スカラー点から native 公開評価点を作る。"""
        stmt, wit = self.make_instance(seed)
        x = int(np.random.Generator(np.random.PCG64(seed ^ 0x5A17)).integers(0, self.p.q, dtype=np.uint64))
        z = np.zeros(self.p.d, dtype=np.uint64)
        z[0] = pow(x, self.p.d, self.p.q)
        x0, x1, x2 = eval_vectors(self.p, z.tolist())
        stmt.z = z
        stmt.x0, stmt.x1, stmt.x2 = map(lambda a: np.asarray(a, dtype=np.uint64), (x0, x1, x2))
        stmt.u = self.cpu(self.tensor(stmt, wit.f)[1])
        # g は公開 inner statement の extra opening u そのもの。
        g = stmt.u.copy()
        y = sum(int(g[k]) * pow(x, k, self.p.q) for k in range(self.p.d)) % self.p.q
        stmt.table5_x, stmt.table5_y = x, y
        stmt.table5_g, stmt.table5_z = g.copy(), z.copy()
        return stmt, wit

    def verify(self, stmt, tr):
        try:
            p = self.profile
            expected_shapes = {
                "A1": (self.p.n, self.p.r1 * self.p.n * self.p.alpha, self.p.d),
                "A2": (self.p.n, self.p.r2 * self.p.n * self.p.alpha, self.p.d),
                "t": (self.p.r0 * self.p.n, self.p.d), "z": (self.p.d,),
                "x0": (self.p.r0, self.p.d), "x1": (self.p.r1, self.p.d),
                "x2": (self.p.r2 * self.p.n, self.p.d), "u": (self.p.d,),
            }
            for name in ("A1", "A2", "t", "z", "x0", "x1", "x2", "u"):
                value = getattr(stmt, name, None)
                if (not isinstance(value, np.ndarray) or value.dtype != np.uint64
                        or value.shape != expected_shapes[name] or np.any(value >= p.q)):
                    return False, ["format_" + name]
            for name in ("table5_g", "table5_z"):
                value = getattr(stmt, name, None)
                if (not isinstance(value, np.ndarray) or value.dtype != np.uint64
                        or value.ndim != 1 or value.shape != (p.d,) or np.any(value >= p.q)):
                    return False, ["format_" + name]
            if type(stmt.table5_x) is not int or type(stmt.table5_y) is not int:
                return False, ["format_bridge"]
            if not check_public_bridge(p, stmt.table5_x, stmt.table5_y,
                                       stmt.table5_g.tolist(), stmt.table5_z.tolist()):
                return False, ["bridge"]
            if not np.array_equal(stmt.u, stmt.table5_g) or not np.array_equal(stmt.z, stmt.table5_z):
                return False, ["bridge_statement_binding"]
            expected = eval_vectors(self.p, stmt.table5_z.tolist())
            if any(not np.array_equal(getattr(stmt, name), np.asarray(value, dtype=np.uint64))
                   for name, value in zip(("x0", "x1", "x2"), expected)):
                return False, ["bridge_eval_vectors"]
            # GPU/CPU 共通の厳密重み・canonical 符号検査。
            for name in ("c1", "c2"):
                a = getattr(tr, name, None)
                if not isinstance(a, np.ndarray) or a.dtype != np.uint64 or a.ndim != 2 or a.shape[1] != p.d:
                    return False, ["format_" + name]
                if np.any(a >= p.q) or any(int(np.count_nonzero(row)) != 39 or
                    np.any((row != 0) & (row != 1) & (row != p.q - 1)) for row in a):
                    return False, ["challenge_weight_39"]
            return super().verify(stmt, tr)
        except (AttributeError, TypeError, ValueError, OverflowError, IndexError):
            return False, ["format_public"]

    def recover(self, stmt, transcripts):
        result = super().recover(stmt, transcripts)
        try:
            bridge_ok = check_public_bridge(self.profile, stmt.table5_x, stmt.table5_y,
                                            stmt.table5_g.tolist(), stmt.table5_z.tolist())
            binding_ok = np.array_equal(stmt.u, stmt.table5_g) and np.array_equal(stmt.z, stmt.table5_z)
        except (AttributeError, TypeError, ValueError, OverflowError):
            bridge_ok = binding_ok = False
        result.checks["bridge_public"] = bool(bridge_ok)
        result.checks["bridge_statement_binding"] = bool(binding_ok)
        if result.status == "recovered" and not (bridge_ok and binding_ok and all(result.checks.values())):
            result.status, result.f = "recovered_checks_failed", None
        return result
