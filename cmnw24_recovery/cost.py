"""実行前の費用見積もり。大きな密行列を作る前に、規模と計算量をここで確認する。

数値はすべて「要素演算の回数」「整数の個数」の概算で、定数倍は含まない。
"""

from __future__ import annotations

import math

from .params import Params

# Python の int 1 個 + list のポインタの概算バイト数（60 ビット程度の値を想定）
BYTES_PER_PY_INT = 40


def estimate(p: Params, sessions: int | None = None) -> dict:
    d = p.dims()
    B = p.r * p.n * p.tau * p.alpha
    m_lb = p.r**p.ell  # 計数下界: mκ ≥ r^ℓκ
    m = sessions if sessions is not None else m_lb
    unknowns = sum(d["s"]) + p.L

    # 構造化復元（各層 j の設計行列 r^jκ 列 + 右辺 B 列）。逐次掃き出しの上限概算。
    layers = []
    for j in range(1, p.ell + 1):
        Nj = p.r**j * p.kappa
        rows = min(m, max(p.r**j, 1)) * p.kappa
        ops = rows * Nj * (Nj / 2 + B)
        layers.append(
            {
                "j": j,
                "design_cols": Nj,
                "rhs_cols": B,
                "min_sessions": p.r**j,
                "elim_ops": ops,
                "memory_bytes": Nj * (Nj + B) * BYTES_PER_PY_INT,
            }
        )

    # 正直な証明者 1 セッション分（折り畳み・部分評価の要素数の合計）
    prover = 0
    for i in range(p.ell):
        prover += sum(p.s_len(j + 1) for j in range(p.ell - i))  # s の折り畳み（入力長）
        prover += p.r ** (p.ell - i + 1) * p.kappa * p.n * p.tau  # f の折り畳み
    prover += 2 * p.L * p.ell  # v_i の部分評価（概算）

    # 密な完全線形モデル（参考: 作らない）
    dense_rows = m * (p.ell + 1) * (d["y"] + d["v"]) + d["t"] + sum(d["s"][:-1]) // p.alpha + p.L + d["u"]
    dense_entries = dense_rows * unknowns

    return {
        "params": {
            "q_bits": p.q.bit_length(),
            "n": p.n,
            "r": p.r,
            "kappa": p.kappa,
            "tau": p.tau,
            "ell": p.ell,
            "delta": p.delta,
            "alpha": p.alpha,
            "L": p.L,
            "log2_L": math.log2(p.L),
        },
        "witness_sizes": {"s": d["s"], "f": p.L, "unknowns_total": unknowns},
        "transcript_entries": (p.ell + 1) * (d["y"] + d["v"]),
        "proof_bits_sec53": p.proof_bits_formula(),
        "max_norm_y_ell": p.beta_y(p.ell),
        "norm_fits_q_half": p.beta_y(p.ell) < p.q // 2,
        "sessions_lower_bound": m_lb,
        "sessions_assumed": m,
        "prover_ops_per_session": prover,
        "prover_ops_total": prover * m,
        "structured_layers": layers,
        "structured_elim_ops_total": sum(x["elim_ops"] for x in layers),
        "dense_full_model": {
            "rows": dense_rows,
            "cols": unknowns,
            "entries": dense_entries,
            "memory_bytes": dense_entries * BYTES_PER_PY_INT,
            "elim_ops": dense_rows * unknowns * unknowns / 2,
        },
    }


def human_bytes(x: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB", "PB"):
        if x < 1024:
            return f"{x:.1f}{unit}"
        x /= 1024
    return f"{x:.1f}EB"
