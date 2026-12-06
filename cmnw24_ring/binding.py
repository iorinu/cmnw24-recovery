"""Appendix A 環方式の opening 検査と評価 binding の観測（研究用）。

このモジュールは 2 つのことを分けて扱う。

1. `ring_open_check` / `judge_openings`:
   Eq.(18) のコミットメント関係 `f = G s2`, `G s1 = (I⊗A2) s2`, `t = (I⊗A1) s1` と
   ノルム上限を、`scheme.commit` とは別の関数で検査する。`judge_openings` は同じ `t` に対する
   2 つの有効 opening で `f` が異なるかを判定する。環方式の SIS 帰着（Appendix D 相当）は
   未実装なので、これは opening レベルの観測であり、完全な binding 判定ではない。

2. `evaluation_binding_observation`:
   同じ評価点で異なる評価値 `u ≠ u′` を持つ 2 つの opening について、検証者が毎回新しい
   チャレンジを選ぶ対話証明を両方受理できるかを 1 回観測する。チャレンジは外から指定できない。

乱数は再現用の `random.Random` であり、暗号学的乱数ではない。実用パラメータの安全性について
何も主張しない。
"""

from __future__ import annotations

import random
from dataclasses import dataclass

from . import scheme
from .params import RingParams
from .ring import Ring

DEFAULT_MAX_POINTS = 4096
MAX_POINTS = 1_000_000


def _is_int(x) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def _is_ring_vec(v, n: int, d: int) -> bool:
    return (isinstance(v, (list, tuple)) and len(v) == n
            and all(isinstance(a, (list, tuple)) and len(a) == d and all(_is_int(x) for x in a) for a in v))


def _is_ring_elem(v, d: int) -> bool:
    return isinstance(v, (list, tuple)) and len(v) == d and all(_is_int(x) for x in v)


def _is_ring_matrix(A, rows: int, cols: int, d: int) -> bool:
    return (isinstance(A, (list, tuple)) and len(A) == rows
            and all(_is_ring_vec(row, cols, d) for row in A))


def _norm_ring_vec(R: Ring, v) -> int:
    return max((max(abs(R.center(x)) for x in a) for a in v), default=0)


def _sub_ring_vec(p: RingParams, a, b) -> list[list[int]]:
    q = p.q
    return [[(x - y) % q for x, y in zip(xa, xb)] for xa, xb in zip(a, b)]


def _gadget_apply(p: RingParams, s) -> list[list[int]]:
    """G_m·s。密行列を作らず、α 個ずつの δ 進結合で計算する。"""
    alpha, q = p.alpha, p.q
    if len(s) % alpha:
        raise ValueError("gadget の入力長が α の倍数でない")
    pw = [pow(p.delta, k, q) for k in range(alpha)]
    out = []
    for i in range(len(s) // alpha):
        blk = s[i * alpha:(i + 1) * alpha]
        out.append([sum(pw[k] * blk[k][c] for k in range(alpha)) % q for c in range(p.d)])
    return out


def _mat_blocks(p: RingParams, A, s, nblocks: int) -> list[list[int]]:
    """(I_{nblocks} ⊗ A)·s（A は環行列、s は環ベクトル）。"""
    R = Ring(p.q, p.d)
    es = [R.enc(a) for a in s]
    w = len(A[0])
    out = []
    for b in range(nblocks):
        block = es[b * w:(b + 1) * w]
        for row in A:
            out.append(R.dec(sum(R.enc(a) * x for a, x in zip(row, block))))
    return out


@dataclass(frozen=True)
class Opening:
    """環方式の opening (f, s1, s2)。f は capacity 個の R_q 元（末尾パディング込み）。"""

    f: tuple
    s1: tuple
    s2: tuple

    @classmethod
    def of(cls, f, s1, s2) -> "Opening":
        def freeze(v):
            return tuple(tuple(int(x) for x in a) for a in v)
        return cls(freeze(f), freeze(s1), freeze(s2))

    def witness(self) -> scheme.Witness:
        return scheme.Witness(s1=[list(a) for a in self.s1],
                              s2=[list(a) for a in self.s2],
                              f=[list(a) for a in self.f])


def ring_open_check(p: RingParams, A1, A2, t, f, s1, s2) -> dict:
    """Eq.(18) の関係とノルム上限を独立に検査する。{"ok": bool, "failures": [...]} を返す。"""
    q, d = p.q, p.d
    fails: list[str] = []
    dims = p.dims()
    if not _is_ring_matrix(A1, dims["A1"][0], dims["A1"][1], d):
        fails.append("shape: A1")
    if not _is_ring_matrix(A2, dims["A2"][0], dims["A2"][1], d):
        fails.append("shape: A2")
    if not _is_ring_vec(t, dims["t"], d):
        fails.append("shape: t")
    if not _is_ring_vec(f, dims["f"], d):
        fails.append("shape: f")
    if not _is_ring_vec(s1, dims["s1"], d):
        fails.append("shape: s1")
    if not _is_ring_vec(s2, dims["s2"], d):
        fails.append("shape: s2")
    if fails:
        return {"ok": False, "failures": fails}

    # A1/A2 は環元の行列。_is_ring_vec は行数×列数を環元数として検査する。
    A1m = [[list(a) for a in row] for row in A1]
    A2m = [[list(a) for a in row] for row in A2]
    fv = [list(a) for a in f]
    s1v = [list(a) for a in s1]
    s2v = [list(a) for a in s2]
    tv = [list(a) for a in t]

    if _gadget_apply(p, s2v) != [[x % q for x in a] for a in fv]:
        fails.append("G s2 ≠ f")
    if _mat_blocks(p, A2m, s2v, p.r0 * p.r1) != [[x % q for x in a] for a in _gadget_apply(p, s1v)]:
        fails.append("G s1 ≠ (I⊗A2) s2")
    if _mat_blocks(p, A1m, s1v, p.r0) != [[x % q for x in a] for a in tv]:
        fails.append("A1 s1 ≠ t")
    if _norm_ring_vec(Ring(q, d), s1v) > p.beta1:
        fails.append(f"norm of s1 exceeds β1={p.beta1}")
    if _norm_ring_vec(Ring(q, d), s2v) > p.beta2:
        fails.append(f"norm of s2 exceeds β2={p.beta2}")
    return {"ok": not fails, "failures": fails}


def judge_openings(p: RingParams, A1, A2, t, op0: Opening, op1: Opening) -> dict:
    """同じ t に対する 2 つの有効 opening で f が異なるかを検査する。

    環方式の SIS 抽出は未実装なので `full_gate` は常に false。`binding_broken` は
    opening レベル（両方が有効で f が mod q で異なる）だけを意味する。
    """
    out: dict = {"binding_broken": False, "full_gate": False,
                 "sis_extraction": "not_implemented", "open_check": [None, None]}
    if not all(_is_ring_vec(x, p.capacity, p.d) for x in (op0.f, op1.f)):
        out["reason"] = "malformed_input"
        return out
    oc = [ring_open_check(p, A1, A2, t, op.f, op.s1, op.s2) for op in (op0, op1)]
    out["open_check"] = [x["ok"] for x in oc]
    out["failures"] = [x["failures"] for x in oc]
    if not all(out["open_check"]):
        out["reason"] = "invalid_opening"
        return out
    out["f_distinct_mod_q"] = ([[x % p.q for x in a] for a in op0.f]
                               != [[x % p.q for x in a] for a in op1.f])
    if not out["f_distinct_mod_q"]:
        out["reason"] = "same_f"
        return out
    R = Ring(p.q, p.d)
    delta_f = _sub_ring_vec(p, op0.f, op1.f)
    delta_s1 = _sub_ring_vec(p, op0.s1, op1.s1)
    delta_s2 = _sub_ring_vec(p, op0.s2, op1.s2)
    out["delta"] = {
        "f_nonzero": any(any(x for x in a) for a in delta_f),
        "norm_s1": _norm_ring_vec(R, delta_s1),
        "norm_s2": _norm_ring_vec(R, delta_s2),
        "bound_2beta1": 2 * p.beta1,
        "bound_2beta2": 2 * p.beta2,
        "A1_delta_s1_zero": not any(any(x for x in a)
                                    for a in _mat_blocks(p, A1, delta_s1, p.r0)),
        "G_delta_s1_equals_A2_delta_s2": (
            _gadget_apply(p, delta_s1) == _mat_blocks(p, A2, delta_s2, p.r0 * p.r1)),
    }
    out["binding_broken"] = True
    out["reason"] = "distinct_f_both_open"
    return out


def evaluation_binding_observation(p: RingParams, A1, A2, t, op0: Opening, op1: Opening,
                                   points, verifier_seed: int,
                                   max_points: int = DEFAULT_MAX_POINTS) -> dict:
    """同じ評価点で u ≠ u′ を、新鮮なチャレンジの対話で両方受理できるか 1 回観測する。

    points は攻撃者が選ぶ評価点（R_q の元）の候補。`z` は長さ d の係数リスト。
    チャレンジは verifier_seed から検証者自身が引く。
    """
    if not (_is_int(max_points) and 1 <= max_points <= MAX_POINTS):
        raise ValueError(f"max_points は 1..{MAX_POINTS} の整数")
    out: dict = {"status": None, "point": None, "u": None, "accepted": None,
                 "failures": None, "verifier_seed": verifier_seed,
                 "points_examined": 0}
    oc = [ring_open_check(p, A1, A2, t, op.f, op.s1, op.s2) for op in (op0, op1)]
    if not all(x["ok"] for x in oc):
        out["status"] = "invalid_opening"
        out["failures"] = [x["failures"] for x in oc]
        return out
    covered: set = set()
    chosen = None
    for z in points:
        if not _is_ring_elem(z, p.d):
            raise ValueError("評価点は長さ d の整数リストでなければならない")
        zc = tuple(x % p.q for x in z)
        if zc in covered:
            continue
        if len(covered) >= max_points:
            break
        covered.add(zc)
        X = scheme.eval_vectors(p, list(zc))
        u0 = scheme.tensor_eval(p, [list(a) for a in op0.f], *X)[1]
        u1 = scheme.tensor_eval(p, [list(a) for a in op1.f], *X)[1]
        if u0 != u1:
            chosen = (zc, X, u0, u1)
            break
    out["points_examined"] = len(covered)
    if chosen is None:
        out["status"] = "no_distinguishing_point_within_cap"
        return out
    z, X, u0, u1 = chosen
    vrng = random.Random(verifier_seed)
    runs = []
    for op, u in ((op0, u0), (op1, u1)):
        stmt = scheme.Statement(A1=[[list(a) for a in row] for row in A1],
                                A2=[[list(a) for a in row] for row in A2],
                                t=[list(a) for a in t], z=list(z),
                                x0=X[0], x1=X[1], x2=X[2], u=u)
        tr = scheme.run_session(p, stmt, scheme.Prover(p, stmt, op.witness()), vrng)
        ok, reason = scheme.verify(p, stmt, tr)
        runs.append({"accepted": ok, "reason": reason})
    out.update(point=list(z), u=[u0, u1],
               accepted=[r["accepted"] for r in runs],
               failures=[r["reason"] for r in runs])
    out["status"] = ("observed_distinct_values_both_accepted"
                     if all(out["accepted"]) else "rejected")
    out["note"] = "この 1 回の対話の観測であり、繰り返しで評価 binding の定義を満たすかは別問題。"
    return out
