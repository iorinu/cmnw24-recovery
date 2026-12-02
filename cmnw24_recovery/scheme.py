"""§4 の基本コミットメントと §5.1 Fig. 6 の基本対話型評価証明。

式番号は論文に対応させている:
- Commit / Open : §4
- P_i, V_i      : Fig. 6 下段, 式 (12)
- NextX_i       : 式 (13)(14)
- NextW_i       : 式 (15)(16)
- 最終関係 R_0  : Fig. 6 中段で i = ℓ としたもの（z_ℓ = w_ℓ = (y_ℓ, v_ℓ)）

論文の記法上の注意（照合結果）:
- G_{rκnτ} は §5.2 の証明どおり I_{rκτ} ⊗ G_n（G_n = g ⊗ I_n）として実装する。
- ノルム上限は Lemma 2 の β_{ℓ-i} = (rκ)^i β を使う（§5.1 冒頭の β_{ℓ-i-1} = (rκ)^i β は 1 ずれている）。
- Open の (I_{r^{j+1}κnτ} ⊗ A) は次元が合わないので、関係 R の (I_{r^{j+1}κτ} ⊗ A) を使う。
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field

from .kron import apply_CT_kron_I, apply_I_kron_M, gadget, gadget_inverse
from .params import Params


@dataclass
class Statement:
    """公開情報: A, t, (X_j)_{j=0..ℓ}, u。"""

    A: list[list[int]]
    t: list[int]
    X: list[list[list[int]]]
    u: list[int]


@dataclass
class Witness:
    """秘密 witness ω = ((s_j)_{j=0..ℓ}, f)。"""

    s: list[list[int]]
    f: list[int]


@dataclass
class Transcript:
    """1 セッション分: z_i = (y_i, v_i)（i=0..ℓ）と C_{i+1}（i=0..ℓ-1）。"""

    y: list[list[int]] = field(default_factory=list)
    v: list[list[int]] = field(default_factory=list)
    C: list[list[list[int]]] = field(default_factory=list)


# ---- 補助 ----
def _G(p: Params, s: list[int]) -> list[int]:
    return gadget(s, p.n, p.alpha, p.delta, p.q, p.gadget_layout)


def _Ginv(p: Params, w: list[int]) -> list[int]:
    return gadget_inverse([x % p.q for x in w], p.n, p.alpha, p.delta, p.gadget_layout)


def _IA(p: Params, A, s: list[int]) -> list[int]:
    """(I ⊗ A)·s mod q。I の大きさは s の長さから決まる。"""
    return apply_I_kron_M(A, s, p.q)


def univariate_points(p: Params, x: int) -> list[list[list[int]]]:
    """§6 / Lemma 13（r_i = r, R_i = r^i）: X_j = x_j^T, x_j[m] = x^{r^j m}。τ = 1 のみ。"""
    if p.tau != 1:
        raise ValueError("一変数多項式の評価点は τ = 1 のときだけ定義する")
    return [[[pow(x, (p.r**j) * m, p.q) for m in range(p.r)]] for j in range(p.ell + 1)]


def evaluate(p: Params, X, f: list[int]) -> list[int]:
    """u = (I_{κn} ⊗ X_ℓ)···(I_{r^ℓκn} ⊗ X_0)·f。X_0 から順に掛ける。"""
    v = list(f)
    for j in range(p.ell + 1):
        v = apply_I_kron_M(X[j], v, p.q)
    return v


def partial_eval(p: Params, X, f_i: list[int], upto: int) -> list[int]:
    """X_0, …, X_{upto-1} だけを掛けた部分評価（v_i の計算用）。"""
    v = list(f_i)
    for j in range(upto):
        v = apply_I_kron_M(X[j], v, p.q)
    return v


# ---- §4 コミットメント ----
def setup(p: Params, rng: random.Random) -> list[list[int]]:
    rows, cols = p.dims()["A"]
    return [[rng.randrange(p.q) for _ in range(cols)] for _ in range(rows)]


def commit(p: Params, A, f: list[int]) -> tuple[list[int], list[list[int]]]:
    """s_ℓ = G^{-1}(f)、s_j = G^{-1}((I ⊗ A)·s_{j+1})、t = (I_{κτ} ⊗ A)·s_0。"""
    if len(f) != p.L:
        raise ValueError(f"|f| = {len(f)} ≠ L = {p.L}")
    s = [None] * (p.ell + 1)
    s[p.ell] = _Ginv(p, f)
    for j in range(p.ell - 1, -1, -1):
        s[j] = _Ginv(p, _IA(p, A, s[j + 1]))
    t = _IA(p, A, s[0])
    return t, s  # type: ignore[return-value]


def _norm(v: list[int]) -> int:
    return max((abs(x) for x in v), default=0)


def open_check(p: Params, A, t, f, s) -> bool:
    """§4 Open（行列の大きさは関係 R の版）。"""
    strict_int = lambda x: isinstance(x, int) and not isinstance(x, bool)
    if not isinstance(A, (list, tuple)) or len(A) != p.n or any(
            not isinstance(row, (list, tuple)) or len(row) != p.dims()["A"][1] or
            any(not strict_int(x) for x in row) for row in A):
        return False
    if (not isinstance(t, (list, tuple)) or len(t) != p.dims()["t"] or
            any(not strict_int(x) for x in t) or not isinstance(f, (list, tuple)) or
            len(f) != p.L or any(not strict_int(x) for x in f)):
        return False
    if not isinstance(s, (list, tuple)) or any(not isinstance(layer, (list, tuple)) or
            any(not strict_int(x) for x in layer) for layer in s):
        return False
    if len(s) != p.ell + 1 or any(len(s[j]) != p.s_len(j) for j in range(p.ell + 1)):
        return False
    if _IA(p, A, s[0]) != [x % p.q for x in t]:
        return False
    for j in range(p.ell):
        if _G(p, s[j]) != _IA(p, A, s[j + 1]):
            return False
    if _G(p, s[p.ell]) != [x % p.q for x in f]:
        return False
    return all(_norm(sj) <= p.beta0 for sj in s)


def relation_holds(p: Params, stmt: Statement, wit: Witness) -> bool:
    """(x, w) ∈ R_{ℓ,β}（§5）。"""
    return open_check(p, stmt.A, stmt.t, wit.f, wit.s) and evaluate(p, stmt.X, wit.f) == stmt.u


def make_instance(p: Params, rng: random.Random, x: int | None = None) -> tuple[Statement, Witness]:
    """乱数の f と A から (statement, witness) を作る。τ=1 なら一変数評価、τ>1 なら乱数 X_j。"""
    A = setup(p, rng)
    f = [rng.randrange(p.q) for _ in range(p.L)]
    t, s = commit(p, A, f)
    if p.tau == 1:
        X = univariate_points(p, rng.randrange(p.q) if x is None else x)
    else:
        X = [[[rng.randrange(p.q) for _ in range(p.r * p.tau)] for _ in range(p.tau)] for _ in range(p.ell + 1)]
    u = evaluate(p, X, f)
    return Statement(A=A, t=t, X=X, u=u), Witness(s=s, f=f)


# ---- §5.1 Fig. 6 ----
def random_challenge(p: Params, rng: random.Random) -> list[list[int]]:
    """C ← {0,1}^{rκ×κ} を一様に選ぶ。"""
    return [[rng.randrange(2) for _ in range(p.kappa)] for _ in range(p.r * p.kappa)]


def run_session(p: Params, stmt: Statement, wit: Witness, challenge_fn) -> Transcript:
    """正直な証明者で 1 セッションを最初から実行する。

    challenge_fn(i) は z_i を受け取った後に検証者が選ぶ C_{i+1} を返す。
    証明者は毎回 w_0 から始めるので、セッション間で状態を持ち越さない。
    """
    q, r, n, tau, alpha, ell = p.q, p.r, p.n, p.tau, p.alpha, p.ell
    s = [list(x) for x in wit.s]
    f = list(wit.f)
    tr = Transcript()
    for i in range(ell + 1):
        # P_i: y_i = s_0^{(i)}, v_i = Π_{j=1}^{ℓ-i} (I ⊗ X_{ℓ-i-j})·f^{(i)}
        tr.y.append(list(s[0]))
        tr.v.append(partial_eval(p, stmt.X, f, ell - i))
        if i == ell:
            break  # 最後は z_ℓ = w_ℓ = (s_0^{(ℓ)}, f^{(ℓ)})
        C = challenge_fn(i)
        tr.C.append([list(row) for row in C])
        # NextW_i（式 16）: s_j^{(i+1)} = (C^T ⊗ I_{r^{j+1}nτα})·s_{j+1}^{(i)}
        s = [apply_CT_kron_I(C, s[j + 1], r ** (j + 1) * n * tau * alpha, None) for j in range(len(s) - 1)]
        # f^{(i+1)} = (C^T ⊗ I_{r^{ℓ-i}nτ})·f^{(i)}
        f = apply_CT_kron_I(C, f, r ** (ell - i) * n * tau, q)
    return tr


def _shape_error(p: Params, tr: Transcript) -> str | None:
    d = p.dims()
    if len(tr.y) != p.ell + 1 or len(tr.v) != p.ell + 1 or len(tr.C) != p.ell:
        return "round count"
    for i in range(p.ell + 1):
        if len(tr.y[i]) != d["y"] or len(tr.v[i]) != d["v"]:
            return f"length of z_{i}"
        if not all(isinstance(x, int) for x in tr.y[i] + tr.v[i]):
            return f"non-integer in z_{i}"
    for i, C in enumerate(tr.C):
        if len(C) != p.r * p.kappa or any(len(row) != p.kappa for row in C):
            return f"shape of C_{i + 1}"
        if any(x not in (0, 1) for row in C for x in row):
            return f"C_{i + 1} not in {{0,1}}"
    return None


def verify(p: Params, stmt: Statement, tr: Transcript) -> tuple[bool, str]:
    """検証者: すべての V_i（式 12）と最終関係 R_0 を確認する。(受理か, 理由)。"""
    err = _shape_error(p, tr)
    if err:
        return False, f"malformed: {err}"
    q, n, tau, ell = p.q, p.n, p.tau, p.ell
    t_i = [x % q for x in stmt.t]
    u_i = [x % q for x in stmt.u]
    for i in range(ell + 1):
        y, v = tr.y[i], [x % q for x in tr.v[i]]
        if _norm(y) > p.beta_y(i):
            return False, f"norm of y_{i} exceeds (rκ)^{i}β"
        if _IA(p, stmt.A, y) != t_i:
            return False, f"(I⊗A)y_{i} ≠ t^({i})"
        if i < ell:
            if apply_I_kron_M(stmt.X[ell - i], v, q) != u_i:
                return False, f"(I⊗X_{ell - i})v_{i} ≠ u^({i})"
            C = tr.C[i]
            # NextX_i（式 14）
            t_i = apply_CT_kron_I(C, _G(p, y), n * tau, q)
            u_i = apply_CT_kron_I(C, v, n * tau, q)
        else:
            # R_0: G y_ℓ = f^{(ℓ)} = v_ℓ, (I_{κn} ⊗ X_0) v_ℓ = u^{(ℓ)}
            if _G(p, y) != v:
                return False, "G y_ℓ ≠ v_ℓ"
            if apply_I_kron_M(stmt.X[0], v, q) != u_i:
                return False, "(I⊗X_0)v_ℓ ≠ u^(ℓ)"
    return True, "accepted"
