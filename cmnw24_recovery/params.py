"""§4–5 のパラメータと次元。記号は論文 Table 1 に合わせる。

- L = r^{ℓ+1} κ n τ : コミットするベクトル f ∈ Z_q^L の長さ（§4 Setup, Table 1）
- A ∈ Z_q^{n × rnα}
- s_j ∈ Z^{r^{j+1} κ n τ α}（j = 0..ℓ）
- t, u ∈ Z_q^{κnτ}、X_j ∈ Z_q^{τ × rτ}
- y_i ∈ Z^{rκnτα}、v_i ∈ Z_q^{rκnτ}（i = 0..ℓ）
"""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Params:
    q: int  # 法（素数）
    n: int  # A の行数
    r: int  # 折り畳み係数
    kappa: int  # 統計的パラメータ κ（チャレンジ C ∈ {0,1}^{rκ×κ} の列数）
    tau: int  # X_j ∈ Z_q^{τ×rτ} の τ
    ell: int  # G^{-1} の入れ子の深さ ℓ（ラウンド数）
    delta: int  # gadget の基数 δ
    beta: int | None = None  # 正規 opening のノルム上限 β（省略時は Theorem 3 に従い δ）
    gadget_layout: str = "block"  # "block" = §5.2 の I ⊗ G_n、"global" = §3 を字義どおり

    @property
    def alpha(self) -> int:
        """α = ⌈log_δ q⌉（δ^α ≥ q となる最小の α）。整数演算で求める。"""
        a, p = 0, 1
        while p < self.q:
            p *= self.delta
            a += 1
        return a

    @property
    def beta0(self) -> int:
        return self.delta if self.beta is None else self.beta

    @property
    def L(self) -> int:
        return self.r ** (self.ell + 1) * self.kappa * self.n * self.tau

    def beta_y(self, i: int) -> int:
        """y_i に対するノルム上限 β_{ℓ-i} = (rκ)^i β（Lemma 2 の添字付け）。"""
        return (self.r * self.kappa) ** i * self.beta0

    def s_len(self, j: int) -> int:
        return self.r ** (j + 1) * self.kappa * self.n * self.tau * self.alpha

    def dims(self) -> dict:
        r, k, n, t, a = self.r, self.kappa, self.n, self.tau, self.alpha
        return {
            "L": self.L,
            "alpha": a,
            "s": [self.s_len(j) for j in range(self.ell + 1)],
            "A": (n, r * n * a),
            "t": k * n * t,
            "u": k * n * t,
            "X": (t, r * t),
            "y": r * k * n * t * a,
            "v": r * k * n * t,
            "C": (r * k, k),
        }

    def proof_bits_formula(self) -> int:
        """§5.3 の証明サイズ式 Σ_i [rκnτα⌈log((rκ)^i β)⌉ + rκnτ⌈log q⌉]（ビット）。"""
        d = self.dims()
        tot = 0
        for i in range(self.ell + 1):
            tot += d["y"] * math.ceil(math.log2(self.beta_y(i))) + d["v"] * math.ceil(math.log2(self.q))
        return tot


def paper_dimension_findings(p: Params) -> dict:
    """論文中の式の次元を機械的に照合する（誤植の検出用）。

    - Open（§4）は G s_j = (I_{r^{j+1}κnτ} ⊗ A) s_{j+1} と書いている。
    - 関係 R_{ℓ,β}（§5）では (I_{r^{j+1}κτ} ⊗ A) s_{j+1}。
    右辺の行列の列数と s_{j+1} の長さが一致するかを各 j で調べる。
    """
    n, alpha = p.n, p.alpha
    cols_A = p.r * n * alpha
    res_open, res_rel, res_lhs = True, True, True
    for j in range(p.ell):
        target = p.s_len(j + 1)
        res_open &= p.r ** (j + 1) * p.kappa * n * p.tau * cols_A == target
        res_rel &= p.r ** (j + 1) * p.kappa * p.tau * cols_A == target
        # 左辺 G_{r^{j+1}κnτ} s_j の行数と右辺 (I_{r^{j+1}κτ}⊗A) の行数
        res_lhs &= p.r ** (j + 1) * p.kappa * n * p.tau == p.r ** (j + 1) * p.kappa * p.tau * n
    return {
        "open_with_extra_n_consistent": res_open,
        "relation_R_consistent": res_rel and res_lhs,
    }
