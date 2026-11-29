"""小規模専用：公開されている線形関係をすべて Z_q 上の密行列にして、f が一意に決まるかを測る。

未知数 z = (s1 の係数, s2 の係数)。使う関係（すべて z について斉次線形）:
- "full"  : t = (I⊗A1)s1、G s1 − (I⊗A2)s2 = 0、v0、各セッションの y1, v1, p, γ, y2
- "y_only": 各セッションの y2 だけ（構造化解法の s2 層と同じ情報）
線形写像は単位ベクトルを 1 本ずつ入れて列を作る（未知数の個数だけ評価するので大規模では使えない）。
f の未決定次元 = rank([M; F]) − rank(M)（F は z ↦ f[:L] の行列）で、0 なら f は線形モデルで一意。
二値・ノルムなどの非線形条件は使わない。
"""

from __future__ import annotations

import copy

from cmnw24_recovery.field import IncrementalEchelon

from .scheme import Prover, Witness, _enc_A, gadget_apply, mat_blocks, run_session


def _flatten(v):
    return [x for a in v for x in a]


def _outputs(p, stmt, trs, s1, s2, model):
    out = []
    if model == "full":
        out += _flatten(mat_blocks(p, _enc_A(p, stmt, "A1"), s1, p.r0))
        g = gadget_apply(p, s1)
        a2 = mat_blocks(p, _enc_A(p, stmt, "A2"), s2, p.r0 * p.r1)
        out += [(x - y) % p.q for x, y in zip(_flatten(g), _flatten(a2))]
    if trs or model == "full":
        prover = Prover(p, stmt, Witness(s1=s1, s2=s2, f=None))
        if model == "full":
            out += _flatten(prover.msg0())
        for tr in trs:
            r = run_session(p, stmt, prover, None, fixed=tr)
            if model == "full":
                out += _flatten(r.y1) + _flatten(r.v1) + list(r.p) + _flatten(r.gamma)
            out += _flatten(r.y2)
    return out


def linear_model_analysis(p, stmt, transcripts, model):
    # 容量不足だと f_dim = L·d が実際の f の次元と食い違う
    p.require_capacity()
    d = p.d
    n1, n2 = len(_s1_shape(p)), len(_s2_shape(p))
    N = (n1 + n2) * d
    cols, fcols = [], []
    for k in range(N):
        s1 = [[0] * d for _ in range(n1)]
        s2 = [[0] * d for _ in range(n2)]
        if k < n1 * d:
            s1[k // d][k % d] = 1
        else:
            s2[(k - n1 * d) // d][k % d] = 1
        cols.append(_outputs(p, stmt, transcripts, s1, s2, model))
        fcols.append(_flatten(gadget_apply(p, s2)[: p.L]))
    rows = [list(r) for r in zip(*cols)] if cols and cols[0] else []
    ech = IncrementalEchelon(N, p.q)
    for r in rows:
        ech.add(r)
    rank = ech.rank
    ech2 = copy.deepcopy(ech)
    for r in zip(*fcols):
        ech2.add(list(r))
    return {"model": model, "m": len(transcripts), "unknowns": N, "equations": len(rows), "rank": rank,
            "f_dim": p.L * d, "f_undetermined_dim": ech2.rank - rank}


def _s1_shape(p):
    return range(p.r0 * p.r1 * p.n * p.alpha)


def _s2_shape(p):
    return range(p.capacity * p.alpha)
