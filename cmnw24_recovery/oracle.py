"""小規模専用: ω 全体を未知数とする密な線形モデル Mω = b（mod q）を作り、対象ランクを測る。

対象ランク（z = s_j または f, P_z は ω から z を取り出す射影）:
    rank_target(z) = dim z − dim P_z(ker M)
分子が分母に達すれば、観測と整合する z は線形モデルで一意になる。
未知数が L·α 程度になるので、大規模では使わない（cost.py の見積もりを参照）。

model:
  "y_only" : 各トランスクリプトの y_i の観測式と、定義 f = G s_ℓ のみ
  "full"   : 上に加えて v_i の観測式、公開関係 t=(I⊗A)s_0, G s_j=(I⊗A)s_{j+1}, 評価式 u
二値の桁制約・ノルム条件のような非線形条件は含めない。
"""

from __future__ import annotations

from .field import IncrementalEchelon
from .kron import apply_CT_kron_I, apply_I_kron_M
from .params import Params
from .scheme import Statement, Transcript, Witness, _G, evaluate, partial_eval

MAX_UNKNOWNS = 4000  # 密行列を作ってよい未知数の上限（安全装置）


def _matrix_of(func, in_len: int) -> list[list[int]]:
    """線形写像 func を単位ベクトルに当てて行列（行のリスト）にする。"""
    cols = []
    for k in range(in_len):
        e = [0] * in_len
        e[k] = 1
        cols.append(func(e))
    return [list(r) for r in zip(*cols)]


def _fold_s(p: Params, Cs, s):
    """s_i を C_1..C_i で順に折り畳み s_0^{(i)} = y_i にする（NextW の連鎖）。"""
    i = len(Cs)
    for k, C in enumerate(Cs):
        s = apply_CT_kron_I(C, s, p.r ** (i - k) * p.n * p.tau * p.alpha, p.q)
    return s


def _fold_f(p: Params, Cs, f):
    for k, C in enumerate(Cs):
        f = apply_CT_kron_I(C, f, p.r ** (p.ell - k) * p.n * p.tau, p.q)
    return f


def target_ranks(
    p: Params,
    stmt: Statement,
    transcripts: list[Transcript],
    model: str = "full",
    truth: Witness | None = None,
) -> dict:
    q = p.q
    sizes = [p.s_len(j) for j in range(p.ell + 1)] + [p.L]
    names = [f"s{j}" for j in range(p.ell + 1)] + ["f"]
    offs = [sum(sizes[:k]) for k in range(len(sizes))]
    N = sum(sizes)
    if N > MAX_UNKNOWNS:
        raise ValueError(f"未知数 {N} は密モデルの上限 {MAX_UNKNOWNS} を超える")
    ech = IncrementalEchelon(N, q)
    eqs: list[tuple[list[int], int]] = []  # 真値との整合確認用に保持

    def add_block(terms, rhs):
        """terms: [(変数番号, 行列)] の和 = rhs を行ごとに追加。"""
        for row_idx, b in enumerate(rhs):
            row = [0] * N
            for var, mat in terms:
                o = offs[var]
                for c, val in enumerate(mat[row_idx]):
                    if val:
                        row[o + c] = (row[o + c] + val) % q
            ech.add(row + [b % q])
            eqs.append((row, b % q))

    ell = p.ell
    Gmat = {j: _matrix_of(lambda s: _G(p, s), sizes[j]) for j in range(ell + 1)}
    neg = lambda m: [[(-x) % q for x in r] for r in m]  # noqa: E731
    ident = lambda k: [[1 if a == b else 0 for b in range(k)] for a in range(k)]  # noqa: E731

    # 定義 f = G s_ℓ（両モデル共通）
    add_block([(ell, Gmat[ell]), (ell + 1, neg(ident(p.L)))], [0] * p.L)

    if model == "full":
        IA = {j: _matrix_of(lambda s: apply_I_kron_M(stmt.A, s, q), sizes[j]) for j in range(ell + 1)}
        add_block([(0, IA[0])], stmt.t)
        for j in range(ell):
            add_block([(j, Gmat[j]), (j + 1, neg(IA[j + 1]))], [0] * len(Gmat[j]))
        add_block([(ell + 1, _matrix_of(lambda f: evaluate(p, stmt.X, f), p.L))], stmt.u)
    elif model != "y_only":
        raise ValueError(model)

    for tr in transcripts:
        for i in range(ell + 1):
            Cs = tr.C[:i]
            Fy = _matrix_of(lambda s: _fold_s(p, Cs, s), sizes[i])
            add_block([(i, Fy)], tr.y[i])
            if model == "full":
                Fv = _matrix_of(lambda f: partial_eval(p, stmt.X, _fold_f(p, Cs, f), ell - i), p.L)
                add_block([(ell + 1, Fv)], tr.v[i])

    kern = ech.null_space_basis()
    out: dict = {"unknowns": N, "system_rank": ech.rank, "inconsistent": ech.inconsistent}
    for k, name in enumerate(names):
        proj = [v[offs[k] : offs[k] + sizes[k]] for v in kern]
        e = IncrementalEchelon(sizes[k], q)
        for v in proj:
            e.add(v)
        out[name] = (sizes[k] - e.rank, sizes[k])
    if truth is not None:
        w = [x % q for s in truth.s for x in s] + [x % q for x in truth.f]
        out["consistent_with_truth"] = all(sum(a * b for a, b in zip(row, w)) % q == b0 for row, b0 in eqs)
    return out
