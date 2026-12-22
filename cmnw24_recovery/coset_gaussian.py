"""非 toy の gadget 剰余類に対する厳密な離散 Gaussian サンプラ。

`BlockGaussianSampler` は有限体上の小さい q で全剰余類を列挙する。
ここでは gadget `g = (1, δ, ..., δ^{α-1})` の核格子

    L = { y ∈ Z^α : g·y ≡ 0 (mod q) }

の coset `y0 + L` を Gram–Schmidt 基底で枝刈りしながら列挙する。
重みは `exp(-π ||y||² / σ²)` に比例し、列挙半径 R の外側は
`exp(-π (R/σ)²)` で無視できるだけ小さくなるように既定で R = 3.5σ とする。
"""

from __future__ import annotations

import bisect
import math
import random
from fractions import Fraction


class CosetGaussianSampler:
    """`Gy ≡ u (mod q)` を満たす離散 Gaussian を列挙で厳密にサンプルする。"""

    def __init__(
        self,
        q: int,
        delta: int,
        alpha: int,
        sigma: float,
        *,
        n: int = 1,
        layout: str = "block",
        radius_sigma: float = 3.5,
        max_points: int = 200_000,
    ) -> None:
        if not isinstance(q, int) or q <= 1:
            raise ValueError("q は 2 以上の整数である必要があります")
        if not isinstance(delta, int) or delta <= 1:
            raise ValueError("delta は 2 以上の整数である必要があります")
        if not isinstance(alpha, int) or alpha < 1:
            raise ValueError("alpha は 1 以上の整数である必要があります")
        if pow(delta, alpha) < q:
            raise ValueError("δ^α ≥ q が必要です")
        if not (sigma > 0.0 and math.isfinite(sigma)):
            raise ValueError("sigma は正の有限値である必要があります")
        if not isinstance(n, int) or n < 1:
            raise ValueError("n は 1 以上である必要があります")
        if layout not in ("block", "global"):
            raise ValueError("layout は block または global です")
        if radius_sigma <= 0.0:
            raise ValueError("radius_sigma は正である必要があります")
        if max_points < 1:
            raise ValueError("max_points は 1 以上である必要があります")

        self.q = q
        self.delta = delta
        self.alpha = alpha
        self.sigma = float(sigma)
        self.n = n
        self.layout = layout
        self.radius_sigma = float(radius_sigma)
        self.max_points = max_points

        # 核格子の基底行。alpha=1 では q e_0 のみ。
        basis: list[list[int]] = []
        for i in range(alpha - 1):
            row = [0] * alpha
            row[i] = -delta
            row[i + 1] = 1
            basis.append(row)
        last = [0] * alpha
        last[0] = q
        basis.append(last)
        self._basis = basis

        # Gram–Schmidt 基底と係数。基底行列は q に依存して大きくなるため、
        # 直交化だけ Fraction で行い、列挙では倍精度に落とす。
        bstar: list[list[Fraction]] = []
        mu = [[0.0] * alpha for _ in range(alpha)]
        norm2: list[float] = []
        for i in range(alpha):
            vi = [Fraction(x) for x in basis[i]]
            for j in range(i):
                den = sum(x * x for x in bstar[j])
                num = sum(Fraction(basis[i][k]) * bstar[j][k] for k in range(alpha))
                c = num / den
                mu[i][j] = float(c)
                vi = [vi[k] - c * bstar[j][k] for k in range(alpha)]
            bstar.append(vi)
            n2 = sum(x * x for x in vi)
            norm2.append(float(n2))
        self._mu = mu
        self._norm2 = norm2
        self._bstar_float = [[float(x) for x in row] for row in bstar]
        self._stats = {
            "enumeration_calls": 0,
            "enumeration_points_total": 0,
            "enumeration_points_max": 0,
        }

    @property
    def stats(self) -> dict:
        return dict(self._stats)

    def _residue_vector(self, u: int) -> list[int]:
        y0 = [0] * self.alpha
        x, delta = u, self.delta
        for i in range(self.alpha):
            x, y0[i] = divmod(x, delta)
        if x != 0:
            raise ValueError("u が δ^α の範囲に収まっていません")
        return y0

    def _nearest_norm_sq(self, y0: list[int]) -> float:
        """Babai 丸めで原点に近い coset 点を求め、そのノルム²を返す。"""
        a = self.alpha
        cproj = [
            sum(y0[d] * self._bstar_float[i][d] for d in range(a))
            / self._norm2[i]
            for i in range(a)
        ]
        ks = [0] * a
        for i in range(a - 1, -1, -1):
            center = -cproj[i] - sum(
                self._mu[j][i] * ks[j] for j in range(i + 1, a))
            ks[i] = int(math.floor(center + 0.5))
        nearest = [
            y0[d] + sum(ks[i] * self._basis[i][d] for i in range(a))
            for d in range(a)
        ]
        return sum(x * x for x in nearest)

    def sample_block(self, u: int, rng: random.Random) -> list[int]:
        if not (0 <= u < self.q):
            raise ValueError("u は 0 ≤ u < q である必要があります")

        a = self.alpha
        y0 = self._residue_vector(u)
        cproj = [
            sum(y0[d] * self._bstar_float[i][d] for d in range(a))
            / self._norm2[i]
            for i in range(a)
        ]
        radius = max(
            self.radius_sigma * self.sigma,
            math.sqrt(self._nearest_norm_sq(y0))
            + self.radius_sigma * self.sigma,
        )
        radius_sq = radius * radius
        ks = [0] * a
        raw_points: list[tuple[list[int], int]] = []
        basis = self._basis
        mu = self._mu
        norm2 = self._norm2

        def recurse(i: int, partial_sq: float) -> None:
            if i < 0:
                y = [
                    y0[d] + sum(ks[j] * basis[j][d] for j in range(a))
                    for d in range(a)
                ]
                n2 = sum(x * x for x in y)
                if n2 <= radius_sq + 1e-9:
                    raw_points.append((y, n2))
                    if len(raw_points) > self.max_points:
                        raise RuntimeError(
                            "coset Gaussian の列挙点数が上限を超えました")
                return
            remaining = radius_sq - partial_sq
            if remaining < 0.0:
                return
            projected = sum(
                mu[j][i] * ks[j] for j in range(i + 1, a))
            center = -cproj[i] - projected
            half = math.sqrt(max(0.0, remaining) / norm2[i])
            # 中心が q/δ 程度に大きくなることがあるので、浮動小数点の
            # 絶対誤差だけを margin に足す。以前のように中心に比例した
            # 大きな margin を取ると列挙範囲が無駄に広がる。
            err_scale = abs(cproj[i]) + sum(
                abs(mu[j][i] * ks[j]) for j in range(i + 1, a))
            margin = 1e-14 * err_scale + 1e-9
            lo = math.ceil(center - half - margin)
            hi = math.floor(center + half + margin)
            for ki in range(lo, hi + 1):
                diff = ki - center
                new_sq = partial_sq + diff * diff * norm2[i]
                if new_sq <= radius_sq + 1e-7 * max(1.0, radius_sq):
                    ks[i] = ki
                    recurse(i - 1, new_sq)

        recurse(a - 1, 0.0)
        if not raw_points:
            raise RuntimeError("coset Gaussian の候補点が見つかりません")

        # 最小ノルムを基準に重みをずらし、遠い coset でも underflow しないようにする。
        min_n2 = min(n2 for _, n2 in raw_points)
        scale = math.pi / (self.sigma * self.sigma)
        weights = [
            math.exp(-scale * (n2 - min_n2)) for _, n2 in raw_points
        ]
        total = math.fsum(weights)
        target = rng.random() * total
        cum = 0.0
        chosen = raw_points[-1][0]
        for (y, _), w in zip(raw_points, weights):
            cum += w
            if target <= cum:
                chosen = y
                break

        self._stats["enumeration_calls"] += 1
        self._stats["enumeration_points_total"] += len(raw_points)
        self._stats["enumeration_points_max"] = max(
            self._stats["enumeration_points_max"], len(raw_points))
        return list(chosen)

    def g_inv_rand(self, u: list[int], rng: random.Random) -> list[int]:
        n, alpha, layout = self.n, self.alpha, self.layout
        N = len(u)
        for value in u:
            if not (0 <= value < self.q):
                raise ValueError("u の成分は 0 ≤ u < q である必要があります")
        out = [0] * (N * alpha)
        if layout == "block":
            if N % n:
                raise ValueError("u の長さが n の倍数でありません")
            for m in range(N // n):
                base = m * n * alpha
                for k in range(n):
                    ys = self.sample_block(u[m * n + k], rng)
                    for idx in range(alpha):
                        out[base + idx * n + k] = ys[idx]
        else:
            for idx in range(N):
                ys = self.sample_block(u[idx], rng)
                for a in range(alpha):
                    out[a * N + idx] = ys[a]
        return out
