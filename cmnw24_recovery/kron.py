"""Kronecker 積の形をした線形写像と gadget 行列を、密行列を作らずに適用する関数群。

ベクトルはすべて Python の list[int]。添字は「左側の因子が上位、右側の因子が下位」
（行優先で平坦化した Kronecker 積の標準的な並び）とする。
"""

from __future__ import annotations


def apply_I_kron_M(M: list[list[int]], v: list[int], q: int | None) -> list[int]:
    """(I_a ⊗ M)·v を計算する。M は p×c 行列、v は長さ a·c。

    v を長さ c のブロックに区切り、各ブロックに M を掛けるだけなので密行列は不要。
    q=None なら整数のまま、そうでなければ mod q で返す。
    """
    c = len(M[0])
    if len(v) % c:
        raise ValueError(f"長さ {len(v)} は M の列数 {c} の倍数でない")
    out: list[int] = []
    for k in range(0, len(v), c):
        blk = v[k : k + c]
        for row in M:
            val = sum(a * b for a, b in zip(row, blk))
            out.append(val % q if q is not None else val)
    return out


def apply_CT_kron_I(C: list[list[int]], v: list[int], b: int, q: int | None) -> list[int]:
    """(C^T ⊗ I_b)·v を計算する（Fig. 6 の折り畳み）。

    C は rκ×κ の 0/1 行列（論文のチャレンジ C_{i+1} そのもの）。v は長さ rκ·b。
    出力ブロック k（長さ b）は Σ_a C[a][k]·(v のブロック a)。
    C が 0/1 なので、1 のブロックを足し合わせるだけで済む（zip+sum は C 実装で速い）。
    """
    rk = len(C)
    if len(v) != rk * b:
        raise ValueError(f"長さ {len(v)} ≠ rκ·b = {rk}·{b}")
    kappa = len(C[0])
    blocks = [v[a * b : (a + 1) * b] for a in range(rk)]
    out: list[int] = []
    for k in range(kappa):
        sel = [blocks[a] for a in range(rk) if C[a][k]]
        # 一般の係数にも対応（0/1 以外が来ても定義どおりに計算する）
        if all(C[a][k] in (0, 1) for a in range(rk)):
            acc = [sum(col) for col in zip(*sel)] if sel else [0] * b
        else:
            acc = [0] * b
            for a in range(rk):
                if C[a][k]:
                    acc = [x + C[a][k] * y for x, y in zip(acc, blocks[a])]
        out.extend([x % q for x in acc] if q is not None else acc)
    return out


# ---- gadget 行列 ----
# 論文 §3 では G_{n,α,q} = g ⊗ I_n（1 ブロック内で桁が上位、n が下位）。
# §5.2 の証明では G_{r^iκnτ} を I_{r^iκτ} ⊗ G_n として使っており、
# この「ブロック配置」でないと折り畳み (C^T ⊗ I) と可換にならない（テストで確認）。
# layout="global" は §3 の記法を G_{rκnτ} = g ⊗ I_{rκnτ} と字義どおりに読んだ比較用。


def gadget_inverse(w: list[int], n: int, alpha: int, delta: int, layout: str = "block") -> list[int]:
    """G^{-1}: 各成分（0 ≤ w < q の代表元）を基数 δ の α 桁に分解する。"""
    N = len(w)
    out = [0] * (N * alpha)
    if layout == "block":
        if N % n:
            raise ValueError("長さが n の倍数でない")
        for idx, x in enumerate(w):
            m, k = divmod(idx, n)
            base = m * n * alpha + k
            for a in range(alpha):
                x, d = divmod(x, delta)
                out[base + a * n] = d
            if x:
                raise ValueError("α 桁に収まらない")
    elif layout == "global":
        for k, x in enumerate(w):
            for a in range(alpha):
                x, d = divmod(x, delta)
                out[a * N + k] = d
            if x:
                raise ValueError("α 桁に収まらない")
    else:
        raise ValueError(layout)
    return out


def gadget(s: list[int], n: int, alpha: int, delta: int, q: int, layout: str = "block") -> list[int]:
    """G·s mod q（桁を δ^a で重み付けして足し戻す）。"""
    if len(s) % alpha:
        raise ValueError("長さが α の倍数でない")
    N = len(s) // alpha
    pw = [pow(delta, a, q) for a in range(alpha)]
    out = [0] * N
    if layout == "block":
        if N % n:
            raise ValueError("長さが nα の倍数でない")
        for m in range(N // n):
            base = m * n * alpha
            for k in range(n):
                out[m * n + k] = sum(pw[a] * s[base + a * n + k] for a in range(alpha)) % q
    elif layout == "global":
        for k in range(N):
            out[k] = sum(pw[a] * s[a * N + k] for a in range(alpha)) % q
    else:
        raise ValueError(layout)
    return out
