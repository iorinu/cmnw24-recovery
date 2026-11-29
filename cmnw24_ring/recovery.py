"""公開情報（パラメータ・ステートメント・トランスクリプト）だけから witness (s1, s2) と f を復元する。

構造化解法（y1, y2 だけを使う線形モデル）:
- y1^{(k)} = Σ_i c1_i^{(k)} · s1_i：未知ブロック r0 個（各 r1 n α 個の R_q 元）。係数行は c1^{(k)} ∈ R_q^{r0}。
- y2^{(k)} = Σ_{i,j} c1_i^{(k)} c2_j^{(k)} · s2_{i,j}：未知ブロック r0 r1 個。係数行は c1^{(k)} ⊗ c2^{(k)}。
どちらも「同じ係数行列 M（m × K）を全位置 w に共通に使う」R_q 上の連立方程式なので、
M の左逆 T（T·M = I_K）を 1 回求めれば S = T·Y で全位置が一度に解ける。

一意性の判定:
- m < K のとき：Z_q に展開すると方程式 m·d 本に未知数 K·d 個なので必ず解が複数ある（rank_deficient）。
- m ≥ K で可逆なピボットが見つかれば T·M = I_K となり一意（recovered）。
- 可逆なピボットが見つからない列があれば、Z_q に展開した (m·d) × (K·d) 行列のランクを厳密に測って判定する。
"""

from __future__ import annotations

import operator
import time
from dataclasses import dataclass, field

from cmnw24_recovery.field import IncrementalEchelon

from .params import RingParams
from .scheme import (Prover, Statement, Transcript, Witness, _enc_A, gadget_apply, mat_blocks,
                     ring_of, run_session, tensor_eval, verify)

# Z_q 展開でランクを厳密に測る上限（K·d 列）。これを超える場合は判定保留とする
EXPANDED_RANK_LIMIT = 2048


@dataclass
class RecoveryResult:
    status: str  # "recovered" | "rank_deficient" | "undecided"
    s1: list | None
    s2: list | None
    f: list | None
    accepted: list
    rejected: list
    layers: dict
    checks: dict = field(default_factory=dict)
    seconds: dict = field(default_factory=dict)


def _expanded_rank(p: RingParams, rows: list, K: int) -> int:
    """R_q 行列 rows（m × K）を Z_q の (m·d) × (K·d) 行列に展開したランク。"""
    R = ring_of(p)
    ech = IncrementalEchelon(K * p.d, p.q)
    for row in rows:
        rots = [R.rot(c) for c in row]
        for r in range(p.d):
            ech.add([x for rt in rots for x in rt[r]])
    return ech.rank


def left_inverse(p: RingParams, rows: list, K: int):
    """m × K の R_q 行列 rows について T·M = I_K となる K × m 行列 T を求める（単元ピボットの Gauss–Jordan）。

    戻り値 (T, info)。T が None のとき info["status"] が理由。
    """
    R = ring_of(p)
    m = len(rows)
    if m < K:
        return None, {"status": "rank_deficient", "reason": f"counting: m·d={m * p.d} < K·d={K * p.d}"}
    one, zero = R.const(1), R.zero()
    # 拡大行列 [M | I_m]
    A = [list(rows[i]) + [one if j == i else zero for j in range(m)] for i in range(m)]
    used = [False] * m
    pivot_of = []
    for col in range(K):
        piv, inv = None, None
        for i in range(m):
            if not used[i] and any(A[i][col]):
                inv = R.inv(A[i][col])
                if inv is not None:
                    piv = i
                    break
        if piv is None:
            rank = _expanded_rank(p, rows, K) if K * p.d <= EXPANDED_RANK_LIMIT else None
            if rank is not None and rank < K * p.d:
                return None, {"status": "rank_deficient", "reason": "no unit pivot; expanded Z_q rank",
                              "zq_rank": rank, "zq_full": K * p.d}
            return None, {"status": "undecided", "reason": "no unit pivot", "zq_rank": rank, "zq_full": K * p.d}
        used[piv] = True
        A[piv] = [R.mul(inv, x) for x in A[piv]]
        epiv = [R.enc(x) for x in A[piv]]
        for i in range(m):
            if i != piv and any(A[i][col]):
                ef = R.enc(A[i][col])
                A[i] = [R.sub(x, R.dec(ef * y)) for x, y in zip(A[i], epiv)]
        pivot_of.append(piv)
    T = [A[pivot_of[c]][K:] for c in range(K)]
    return T, {"status": "recovered", "pivot_rows": pivot_of}


def solve_layer(p: RingParams, rows: list, rhs: list, K: int):
    """M·S = Y（rhs[k] は長さ W の R_q 元の列）を解き、K ブロックを連結した列を返す。"""
    R = ring_of(p)
    T, info = left_inverse(p, rows, K)
    info["m"], info["K"] = len(rows), K
    if T is None:
        return None, info
    W = len(rhs[0])
    eT = [[R.enc(x) for x in row] for row in T]
    eY = [[R.enc(x) for x in y] for y in rhs]
    cols = [[eY[k][w] for k in range(len(rhs))] for w in range(W)]
    blocks = [[R.dec(sum(map(operator.mul, eT[b], cols[w]))) for w in range(W)] for b in range(K)]
    # 過剰決定の整合性：M·S = Y がすべての行で成り立つか
    eS = [[R.enc(x) for x in blk] for blk in blocks]
    consistent = True
    for row, y in zip(rows, rhs):
        er = [R.enc(c) for c in row]
        for w in range(W):
            if R.dec(sum(er[b] * eS[b][w] for b in range(K))) != y[w]:
                consistent = False
                break
        if not consistent:
            break
    info["consistent"] = consistent
    if not consistent:
        info["status"] = "inconsistent"
        return None, info
    return [x for blk in blocks for x in blk], info


def kron(R, a: list, b: list) -> list:
    return [R.mul(x, y) for x in a for y in b]


def recover(p, stmt, transcripts):
    """公開情報だけから復元する。真の witness は受け取らない。"""
    # 容量不足だと f = fullf[:L] が L 個に満たず、誤った f を「復元」と報告しかねない
    p.require_capacity()
    R = ring_of(p)
    t0 = time.perf_counter()
    acc, rej = [], []
    for k, tr in enumerate(transcripts):
        (acc if verify(p, stmt, tr)[0] else rej).append(k)
    t1 = time.perf_counter()
    trs = [transcripts[k] for k in acc]
    layers = {}
    s1, info1 = solve_layer(p, [tr.c1 for tr in trs], [tr.y1 for tr in trs], p.r0) if trs else \
        (None, {"status": "rank_deficient", "reason": "no accepted transcript", "m": 0, "K": p.r0})
    layers["s1"] = info1
    K2 = p.r0 * p.r1
    s2, info2 = solve_layer(p, [kron(R, tr.c1, tr.c2) for tr in trs], [tr.y2 for tr in trs], K2) if trs else \
        (None, {"status": "rank_deficient", "reason": "no accepted transcript", "m": 0, "K": K2})
    layers["s2"] = info2
    t2 = time.perf_counter()

    checks = {}
    f = None
    if s1 is not None:
        checks["s1_digits_in_0_delta"] = all(0 <= x < p.delta for a in s1 for x in a)
        checks["t_matches"] = mat_blocks(p, _enc_A(p, stmt, "A1"), s1, p.r0) == stmt.t
    if s2 is not None:
        fullf = gadget_apply(p, s2)
        f = fullf[: p.L]
        checks["s2_digits_in_0_delta"] = all(0 <= x < p.delta for a in s2 for x in a)
        checks["u_matches"] = tensor_eval(p, fullf, stmt.x0, stmt.x1, stmt.x2)[1] == stmt.u
        checks["padding_zero"] = all(not any(a) for a in fullf[p.L:])
        if s1 is not None:
            checks["A2_relation"] = gadget_apply(p, s1) == mat_blocks(p, _enc_A(p, stmt, "A2"), s2, K2)
            # 観測したチャレンジで正直な証明者を再実行し、観測トランスクリプトが完全に再現されるか
            prover = Prover(p, stmt, Witness(s1=s1, s2=s2, f=fullf))
            checks["transcripts_reproduced"] = all(
                run_session(p, stmt, prover, None, fixed=tr) == tr for tr in trs)
    t3 = time.perf_counter()

    if s1 is not None and s2 is not None:
        status = "recovered" if all(checks.values()) else "recovered_checks_failed"
    elif "undecided" in (info1["status"], info2["status"]):
        status = "undecided"
    else:
        status = "rank_deficient"
    return RecoveryResult(
        status=status, s1=s1, s2=s2, f=f if status == "recovered" else None, accepted=acc, rejected=rej,
        layers=layers, checks=checks,
        seconds={"verify": round(t1 - t0, 3), "solve": round(t2 - t1, 3), "self_check": round(t3 - t2, 3)},
    )


__all__ = ["recover", "RecoveryResult", "left_inverse", "solve_layer", "Statement", "Transcript"]
