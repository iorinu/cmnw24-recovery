"""binding 判定用の「独立した」具体算術による検査（小規模専用）。

scheme.open_check は kron.py の高速な行列なし適用（I⊗A, G を暗黙に適用）を使う。
ここでは同じ条件を、論文の記号どおりに Kronecker 積の密行列を組み立てて整数のまま掛け、
最後に mod q で比べる。scheme.py / kron.py の関数は一切使わないので、片方の実装の
添字の誤りがもう片方で打ち消されることを避けられる（同じ誤りを二重に書かない限り）。

次元は論文 §4 Open を関係 R の大きさに直した版（Open の I_{r^{j+1}κnτ} ⊗ A は列数が合わない）:
  (I_{κτ} ⊗ A) s_0 = t,
  G_{r^{j+1}κnτ} s_j = (I_{r^{j+1}κτ} ⊗ A) s_{j+1}   (j = 0..ℓ-1),
  G_{r^{ℓ+1}κnτ} s_ℓ = f,
  ‖s_j‖∞ ≤ β.
密行列を作るので大きさに上限を設け、超えたら TooLarge を投げる（黙って省略しない）。
"""

from __future__ import annotations

import math

# 1 回の検査で作る密行列の成分数の上限。G_{r^{ℓ+1}κnτ} が L × Lα で最大になる。
DENSE_ENTRY_CAP = 4_000_000


class TooLarge(Exception):
    """密行列が大きすぎて独立検査を実行しない。"""


# ---- 素朴な密行列演算（整数のまま） ----
def identity(k: int) -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(k)] for i in range(k)]


def kron(X: list[list[int]], Y: list[list[int]]) -> list[list[int]]:
    """Kronecker 積の定義どおり: (X⊗Y)[i·p + a][j·c + b] = X[i][j]·Y[a][b]。"""
    p, c = len(Y), len(Y[0])
    out = []
    for i in range(len(X)):
        for a in range(p):
            row = []
            for j in range(len(X[0])):
                x = X[i][j]
                row.extend(x * Y[a][b] for b in range(c))
            out.append(row)
    return out


def matvec(M: list[list[int]], v: list[int]) -> list[int]:
    """整数のままの行列ベクトル積（mod は呼び出し側で取る）。"""
    if any(len(row) != len(v) for row in M):
        raise ValueError("行列の列数とベクトル長が一致しない")
    return [sum(a * b for a, b in zip(row, v)) for row in M]


def mod_vec(v: list[int], q: int) -> list[int]:
    return [x % q for x in v]


# ---- パラメータから独立に計算する量 ----
def _alpha(q: int, delta: int) -> int:
    """δ^α ≥ q となる最小の α（params.alpha とは別に数え直す）。"""
    a, pw = 0, 1
    while pw < q:
        pw *= delta
        a += 1
    return a


def _beta(p) -> int:
    return p.delta if p.beta is None else p.beta


def gadget_dense(p, rows: int) -> list[list[int]]:
    """G_{rows} の密行列。

    block 配置: G = I_{rows/n} ⊗ (g ⊗ I_n)（§5.2 の証明で使う形）。
    global 配置: G = g ⊗ I_{rows}（§3 の記法を字義どおりに読んだ形）。
    g = (1, δ, …, δ^{α-1}) は 1 × α の行ベクトル。
    """
    alpha = _alpha(p.q, p.delta)
    g = [[p.delta**a for a in range(alpha)]]
    if p.gadget_layout == "block":
        if rows % p.n:
            raise ValueError("G の行数が n の倍数でない")
        return kron(identity(rows // p.n), kron(g, identity(p.n)))
    if p.gadget_layout == "global":
        return kron(g, identity(rows))
    raise ValueError(p.gadget_layout)


def is_strict_int(x) -> bool:
    """厳密な整数か。bool は int のサブクラスなので除き、float（2^53 超で丸めが起きる）も除く。"""
    return isinstance(x, int) and not isinstance(x, bool)


def validate_params(p) -> None:
    """パラメータが厳密な正の整数か（float の q などで丸めた判定をしないため）。不正なら ValueError。"""
    for name in ("q", "n", "r", "kappa", "tau", "delta"):
        v = getattr(p, name)
        if not is_strict_int(v) or v < 1:
            raise ValueError(f"パラメータ {name}={v!r} は正の厳密整数でない")
    if not is_strict_int(p.ell) or p.ell < 0:
        raise ValueError(f"パラメータ ell={p.ell!r} は 0 以上の厳密整数でない")
    if p.beta is not None and (not is_strict_int(p.beta) or p.beta < 0):
        raise ValueError(f"パラメータ beta={p.beta!r} が不正")
    if p.q < 2 or p.delta < 2 or p.r < 2:
        raise ValueError("q, δ, r は 2 以上")


def is_int_matrix(A, rows: int, cols: int) -> bool:
    """rows × cols の厳密整数行列か。"""
    return (
        isinstance(A, (list, tuple))
        and len(A) == rows
        and all(isinstance(row, (list, tuple)) and len(row) == cols and all(is_strict_int(x) for x in row) for row in A)
    )


def _sizes(p) -> dict:
    alpha = _alpha(p.q, p.delta)
    k = p.kappa * p.n * p.tau
    return {
        "alpha": alpha,
        "L": p.r ** (p.ell + 1) * k,
        "t": k,
        "s": [p.r ** (j + 1) * k * alpha for j in range(p.ell + 1)],
    }


def check_feasible(p) -> None:
    """独立検査で作る最大の密行列（G_L は L × Lα）が上限内か。超えたら TooLarge。"""
    validate_params(p)
    # r^{ℓ+1} を整数で作る前に log2 で判定する（巨大な ℓ で巨大整数を作らない）
    log2_L = (p.ell + 1) * math.log2(p.r) + math.log2(p.kappa * p.n * p.tau)
    if 2 * log2_L > math.log2(DENSE_ENTRY_CAP):
        raise TooLarge(f"L ≈ 2^{log2_L:.1f} で密行列が上限 {DENSE_ENTRY_CAP} を超える")
    sz = _sizes(p)
    biggest = sz["L"] * sz["L"] * sz["alpha"]
    if biggest > DENSE_ENTRY_CAP:
        raise TooLarge(f"密行列 {biggest} 成分 > 上限 {DENSE_ENTRY_CAP}")


def _is_int_vector(v, length: int) -> bool:
    # bool・float を除いた厳密整数だけを受け付ける
    return isinstance(v, (list, tuple)) and len(v) == length and all(is_strict_int(x) for x in v)


def independent_open_check(p, A, t, f, s) -> dict:
    """§4 Open の各条件を密行列で検査する。{"ok": bool, "failures": [理由...]} を返す。"""
    check_feasible(p)
    q, sz = p.q, _sizes(p)
    fails: list[str] = []
    rows_A, cols_A = p.n, p.r * p.n * sz["alpha"]
    if not isinstance(A, (list, tuple)) or len(A) != rows_A or any(
            not isinstance(row, (list, tuple)) or len(row) != cols_A for row in A):
        return {"ok": False, "failures": ["shape: A"]}
    if not is_int_matrix(A, rows_A, cols_A):
        return {"ok": False, "failures": ["type: A"]}
    if not _is_int_vector(t, sz["t"]):
        fails.append("shape: t")
    if not _is_int_vector(f, sz["L"]):
        fails.append("shape: f")
    if not isinstance(s, (list, tuple)) or len(s) != p.ell + 1:
        fails.append("shape: number of layers")
    else:
        for j in range(p.ell + 1):
            if not _is_int_vector(s[j], sz["s"][j]):
                fails.append(f"shape: s_{j}")
    if fails:
        return {"ok": False, "failures": fails}

    k_tau = p.kappa * p.tau
    # (I_{κτ} ⊗ A) s_0 = t
    if mod_vec(matvec(kron(identity(k_tau), A), list(s[0])), q) != mod_vec(list(t), q):
        fails.append("(I⊗A)s_0 ≠ t")
    # G s_j = (I_{r^{j+1}κτ} ⊗ A) s_{j+1}
    for j in range(p.ell):
        lhs = matvec(gadget_dense(p, p.r ** (j + 1) * k_tau * p.n), list(s[j]))
        rhs = matvec(kron(identity(p.r ** (j + 1) * k_tau), A), list(s[j + 1]))
        if mod_vec(lhs, q) != mod_vec(rhs, q):
            fails.append(f"G s_{j} ≠ (I⊗A)s_{j + 1}")
    # G s_ℓ = f
    if mod_vec(matvec(gadget_dense(p, sz["L"]), list(s[p.ell])), q) != mod_vec(list(f), q):
        fails.append("G s_ℓ ≠ f")
    # ‖s_j‖∞ ≤ β（整数のまま評価。mod q で縮めない）
    beta = _beta(p)
    for j in range(p.ell + 1):
        if max((abs(x) for x in s[j]), default=0) > beta:
            fails.append(f"norm of s_{j} exceeds β={beta}")
    return {"ok": not fails, "failures": fails}


def _gadget_blockwise(s, n, alpha, delta, q, layout):
    """密行列を作らずに G·s を計算する。"""
    if len(s) % alpha:
        raise ValueError("長さが α の倍数でない")
    rows = len(s) // alpha
    pw = [pow(delta, a, q) for a in range(alpha)]
    out = [0] * rows
    if layout == "block":
        if rows % n:
            raise ValueError("長さが nα の倍数でない")
        for m in range(rows // n):
            base = m * n * alpha
            for k in range(n):
                out[m * n + k] = sum(pw[a] * s[base + a * n + k] for a in range(alpha)) % q
    elif layout == "global":
        for k in range(rows):
            out[k] = sum(pw[a] * s[a * rows + k] for a in range(alpha)) % q
    else:
        raise ValueError(layout)
    return out


def _ia_blockwise(A, s, nblocks, q):
    """密行列を作らずに (I_{nblocks} ⊗ A)·s を計算する。"""
    width = len(A[0])
    out = []
    for b in range(nblocks):
        block = s[b * width:(b + 1) * width]
        if len(block) != width:
            raise ValueError("(I⊗A) の入力長が不足")
        for row in A:
            out.append(sum(a * x for a, x in zip(row, block)) % q)
    return out


def independent_open_check_blockwise(p, A, t, f, s) -> dict:
    """§4 Open を、密行列を構築せずに同じ式で検査する。

    `independent_open_check` と違い、G と I⊗A を行列として展開しない。
    大きな L でもメモリを使わないが、scheme.py / kron.py は使わない。
    """
    validate_params(p)
    q, sz = p.q, _sizes(p)
    fails: list[str] = []
    rows_A, cols_A = p.n, p.r * p.n * sz["alpha"]
    if not isinstance(A, (list, tuple)) or len(A) != rows_A or any(
            not isinstance(row, (list, tuple)) or len(row) != cols_A for row in A):
        return {"ok": False, "failures": ["shape: A"]}
    if not is_int_matrix(A, rows_A, cols_A):
        return {"ok": False, "failures": ["type: A"]}
    if not _is_int_vector(t, sz["t"]):
        fails.append("shape: t")
    if not _is_int_vector(f, sz["L"]):
        fails.append("shape: f")
    if not isinstance(s, (list, tuple)) or len(s) != p.ell + 1:
        fails.append("shape: number of layers")
    else:
        for j in range(p.ell + 1):
            if not _is_int_vector(s[j], sz["s"][j]):
                fails.append(f"shape: s_{j}")
    if fails:
        return {"ok": False, "failures": fails}

    k_tau = p.kappa * p.tau
    if mod_vec(_ia_blockwise(A, list(s[0]), k_tau, q), q) != mod_vec(list(t), q):
        fails.append("(I⊗A)s_0 ≠ t")
    for j in range(p.ell):
        lhs = _gadget_blockwise(list(s[j]), p.n, sz["alpha"], p.delta, q, p.gadget_layout)
        rhs = _ia_blockwise(A, list(s[j + 1]), p.r ** (j + 1) * k_tau, q)
        if lhs != rhs:
            fails.append(f"G s_{j} ≠ (I⊗A)s_{j + 1}")
    if _gadget_blockwise(list(s[p.ell]), p.n, sz["alpha"], p.delta, q, p.gadget_layout) != mod_vec(list(f), q):
        fails.append("G s_ℓ ≠ f")
    beta = _beta(p)
    for j in range(p.ell + 1):
        if max((abs(x) for x in s[j]), default=0) > beta:
            fails.append(f"norm of s_{j} exceeds β={beta}")
    return {"ok": not fails, "failures": fails}


def sis_collision_check_blockwise(p, A, op0, op1) -> dict:
    """Appendix D の SIS 差分条件を、密行列を作らずに検査する。"""
    validate_params(p)
    q, sz = p.q, _sizes(p)
    out: dict = {"ok": False}
    ok_shape = is_int_matrix(A, p.n, p.r * p.n * sz["alpha"])
    for op in (op0, op1):
        ok_shape = ok_shape and isinstance(op.s, (list, tuple)) and len(op.s) == p.ell + 1 and all(
            _is_int_vector(op.s[j], sz["s"][j]) for j in range(p.ell + 1))
    if not ok_shape:
        out["failure"] = "malformed_input"
        return out
    s0 = [list(x) for x in op0.s]
    s1 = [list(x) for x in op1.s]
    k_tau = p.kappa * p.tau
    jstar = None
    for j in range(p.ell, -1, -1):
        nb = p.r ** j * k_tau
        if _ia_blockwise(A, s0[j], nb, q) == _ia_blockwise(A, s1[j], nb, q):
            jstar = j
            break
    out["layer_j"] = jstar
    if jstar is None:
        out["failure"] = "no layer with equal (I⊗A)s_j (t が異なる)"
        return out
    g0 = _gadget_blockwise(s0[jstar], p.n, sz["alpha"], p.delta, q, p.gadget_layout)
    g1 = _gadget_blockwise(s1[jstar], p.n, sz["alpha"], p.delta, q, p.gadget_layout)
    out["G_differs"] = g0 != g1
    if jstar < p.ell:
        nb = p.r ** (jstar + 1) * k_tau
        out["IA_differs_at_next_layer"] = _ia_blockwise(A, s0[jstar + 1], nb, q) != _ia_blockwise(
            A, s1[jstar + 1], nb, q
        )
    delta = [a - b for a, b in zip(s0[jstar], s1[jstar])]
    out["delta"] = delta
    out["delta_norm"] = max((abs(x) for x in delta), default=0)
    out["bound_2beta"] = 2 * _beta(p)
    out["delta_nonzero"] = any(delta)
    out["kernel_ok"] = not any(_ia_blockwise(A, delta, p.r ** jstar * k_tau, q))
    blk = p.r * p.n * sz["alpha"]
    block = None
    for b in range(0, len(delta), blk):
        cand = delta[b:b + blk]
        if any(cand):
            block = (b // blk, cand)
            break
    if block is not None:
        out["sis_block_index"], out["sis_block"] = block
        out["A_block_zero"] = not any(_ia_blockwise(A, block[1], 1, q))
    out["ok"] = bool(
        out["G_differs"]
        and out.get("IA_differs_at_next_layer", True)
        and out["delta_nonzero"]
        and out["kernel_ok"]
        and out["delta_norm"] <= out["bound_2beta"]
        and block is not None
        and out["A_block_zero"]
    )
    return out


def sis_collision_check(p, A, op0, op1) -> dict:
    """Appendix D の帰着を具体的に実行し、SIS 解が得られるかを検査する。

    j* = (I_{r^jκτ} ⊗ A) s_{0,j} ≡ (I_{r^jκτ} ⊗ A) s_{1,j} となる最大の j。
    （論文 (29) は I_{r^jκnτ} と書くが、s_j の長さ r^{j+1}κnτα と列数が合うのは I_{r^jκτ}。）
    このとき G s_{0,j*} ≠ G s_{1,j*} なら Δ = s_{0,j*} − s_{1,j*} は非零で (I⊗A)Δ ≡ 0、‖Δ‖∞ ≤ 2β。
    長さ rnα のブロックに区切った非零ブロックが A 自身の SIS 解になる。
    op0/op1 は f と s を持つ任意のオブジェクト（opening の有効性はここでは前提にしない）。
    """
    check_feasible(p)
    q, sz = p.q, _sizes(p)
    out: dict = {"ok": False}
    # 型と形を先に検査する（float の A や s で丸めた積を比べない）
    ok_shape = is_int_matrix(A, p.n, p.r * p.n * sz["alpha"])
    for op in (op0, op1):
        ok_shape = ok_shape and isinstance(op.s, (list, tuple)) and len(op.s) == p.ell + 1 and all(
            _is_int_vector(op.s[j], sz["s"][j]) for j in range(p.ell + 1))
    if not ok_shape:
        out["failure"] = "malformed_input"
        return out
    s0 = [list(x) for x in op0.s]
    s1 = [list(x) for x in op1.s]
    k_tau = p.kappa * p.tau
    jstar = None
    for j in range(p.ell, -1, -1):
        IA = kron(identity(p.r**j * k_tau), A)
        if mod_vec(matvec(IA, s0[j]), q) == mod_vec(matvec(IA, s1[j]), q):
            jstar = j
            break
    out["layer_j"] = jstar
    if jstar is None:
        out["failure"] = "no layer with equal (I⊗A)s_j (t が異なる)"
        return out
    G = gadget_dense(p, p.r ** (jstar + 1) * k_tau * p.n)
    out["G_differs"] = mod_vec(matvec(G, s0[jstar]), q) != mod_vec(matvec(G, s1[jstar]), q)
    if jstar < p.ell:
        IA1 = kron(identity(p.r ** (jstar + 1) * k_tau), A)
        out["IA_differs_at_next_layer"] = mod_vec(matvec(IA1, s0[jstar + 1]), q) != mod_vec(
            matvec(IA1, s1[jstar + 1]), q
        )
    delta = [a - b for a, b in zip(s0[jstar], s1[jstar])]
    out["delta"] = delta
    out["delta_norm"] = max((abs(x) for x in delta), default=0)
    out["bound_2beta"] = 2 * _beta(p)
    out["delta_nonzero"] = any(delta)
    out["kernel_ok"] = not any(mod_vec(matvec(kron(identity(p.r**jstar * k_tau), A), delta), q))
    blk = p.r * p.n * sz["alpha"]
    block = None
    for b in range(0, len(delta), blk):
        cand = delta[b : b + blk]
        if any(cand):
            block = (b // blk, cand)
            break
    if block is not None:
        out["sis_block_index"], out["sis_block"] = block
        out["A_block_zero"] = not any(mod_vec(matvec(A, block[1]), q))
    out["ok"] = bool(
        out["G_differs"]
        and out.get("IA_differs_at_next_layer", True)
        and out["delta_nonzero"]
        and out["kernel_ok"]
        and out["delta_norm"] <= out["bound_2beta"]
        and block is not None
        and out["A_block_zero"]
    )
    return out
