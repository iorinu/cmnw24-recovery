"""公開情報（A, t, X_j, u と観測したトランスクリプト）だけから witness ω を復元する。

考え方:
  y_j（j ≥ 1）は元の s_j を C_1, …, C_j で順に折り畳んだもの。折り畳みは s_j の
  「上位添字（大きさ r^j κ）」にだけ作用し、下位ブロック（長さ B = rnτα）には恒等なので、

      y_j = (M_t ⊗ I_B)·s_j,   M_t = C_j^T (C_{j-1}^T ⊗ I_r) ··· (C_1^T ⊗ I_{r^{j-1}})  ∈ {0,1,…}^{κ × r^jκ}

  と書ける。s_j を r^jκ × B の行列 S_j とみなすと Y_t = M_t·S_j。トランスクリプトを集めた
  設計行列 D_j = [M_1; M_2; …] が列フルランク（rank = r^jκ）なら S_j は mod q で一意に決まる。
  したがって大きさ (r^jκ)^2 程度の行列だけを扱えばよく、未知数全体（≈ L·α）の密行列は作らない。

  s_0 は y_0 そのもの。f は G·s_ℓ で得る。
  この「y のみの線形モデル」でフルランクになることは一意復元の十分条件であり、
  v_i や公開関係まで使う完全な線形モデルではもっと少ない件数で f が決まる可能性がある
  （小規模では oracle.py の密な計算で比較する）。
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

from .field import IncrementalEchelon
from .params import Params
from .scheme import Statement, Transcript, Witness, _G, relation_holds, run_session, verify


def composite_fold_matrix(p: Params, Cs: list[list[list[int]]]) -> list[list[int]]:
    """C_1..C_j から M_t（κ × r^jκ）を作る。右から順に (C_i^T ⊗ I_b) を掛けていく。"""
    j = len(Cs)
    k = p.kappa
    R = [[1 if a == b else 0 for b in range(k)] for a in range(k)]  # I_κ（b=1 の形）
    for i in range(j, 0, -1):
        C = Cs[i - 1]
        b = p.r ** (j - i)
        rk = p.r * k
        # R: κ × (κ·b)  →  R·(C^T ⊗ I_b): κ × (rκ·b)
        # 成分: res[k0][a·b + x] = Σ_{k'} R[k0][k'·b + x]·C[a][k']
        newR = []
        for row in R:
            out = [0] * (rk * b)
            for a in range(rk):
                Ca = C[a]
                for kp in range(k):
                    if Ca[kp]:
                        c = Ca[kp]
                        src = row[kp * b : (kp + 1) * b]
                        dst = a * b
                        for x in range(b):
                            out[dst + x] += c * src[x]
            newR.append(out)
        R = newR
    return R


@dataclass
class LayerInfo:
    j: int
    rank: int  # 設計行列 D_j のランク
    full_rank: int  # 列数 r^jκ（j=0 は直接観測なので 1）
    determined: bool
    first_full_at: int | None  # 何件目でフルランクに達したか
    nullity_dim: int  # y のみモデルで s_j に残る自由度 (r^jκ - rank)·B
    transcripts_used: int


@dataclass
class RecoveryResult:
    status: str  # "recovered" / "rank_deficient" / "inconsistent" / "no_valid_transcripts"
    witness: Witness | None
    layers: list[LayerInfo]
    rejected: list[int]  # 検証で拒否したため使わなかったトランスクリプトの番号
    checks: dict = field(default_factory=dict)
    partial: dict = field(default_factory=dict)
    seconds: dict = field(default_factory=dict)

    def summary(self) -> str:
        parts = [f"status={self.status}", f"rejected={self.rejected}"]
        for L in self.layers:
            parts.append(
                f"s_{L.j}: rank {L.rank}/{L.full_rank} first_full_at={L.first_full_at} nullity={L.nullity_dim}"
            )
        parts.append(f"checks={self.checks}")
        return "; ".join(parts)


def _lift(x: int, q: int) -> int:
    """mod q の代表元を対称区間 (-q/2, q/2] の整数に戻す（正規 opening は 0 ≤ s < δ ≪ q）。"""
    return x - q if x > q // 2 else x


def recover(params: Params, stmt: Statement, transcripts: list[Transcript]) -> RecoveryResult:
    """公開情報だけを入力として ω を復元する。真の witness は受け取らない。"""
    p = params
    q, B = p.q, p.r * p.n * p.tau * p.alpha
    t0 = time.perf_counter()
    valid: list[Transcript] = []
    rejected: list[int] = []
    for idx, tr in enumerate(transcripts):
        ok, _ = verify(p, stmt, tr)
        (valid.append(tr) if ok else rejected.append(idx))
    secs = {"verify": time.perf_counter() - t0}
    if not valid:
        return RecoveryResult("no_valid_transcripts", None, [], rejected, seconds=secs)

    layers: list[LayerInfo] = []
    rec_s: list[list[int] | None] = []

    # j = 0: y_0 = s_0 が平文で送られる
    s0 = valid[0].y[0]
    same = all(tr.y[0] == s0 for tr in valid)
    layers.append(LayerInfo(0, 1, 1, same, 1 if same else None, 0, len(valid)))
    rec_s.append(list(s0) if same else None)

    t1 = time.perf_counter()
    for j in range(1, p.ell + 1):
        N = p.r**j * p.kappa
        ech = IncrementalEchelon(N, q)
        first = None
        used = 0
        for tr in valid:
            M = composite_fold_matrix(p, tr.C[:j])
            y = tr.y[j]
            for k in range(p.kappa):
                ech.add(M[k] + y[k * B : (k + 1) * B])
            used += 1
            if ech.rank == N:
                first = used
                break  # フルランクに達したら以降の行は不要（整合性は後で再現検査する）
        X = ech.solve()
        det = X is not None and not ech.inconsistent
        layers.append(LayerInfo(j, ech.rank, N, det, first, (N - ech.rank) * B, used))
        rec_s.append([_lift(v, q) for row in X for v in row] if det else None)
    secs["solve"] = time.perf_counter() - t1

    partial = {"s": rec_s}
    if not all(L.determined for L in layers):
        return RecoveryResult("rank_deficient", None, layers, rejected, partial=partial, seconds=secs)

    # すべて決まった: f = G s_ℓ（mod q）
    f = _G(p, rec_s[p.ell])
    wit = Witness(s=rec_s, f=f)  # type: ignore[arg-type]
    t2 = time.perf_counter()
    checks = {"relation_holds": relation_holds(p, stmt, wit)}
    # 観測した全チャレンジで正直な証明者を再実行し、観測値と完全一致するか（公開情報のみの自己検査）
    checks["transcripts_reproduced"] = all(
        run_session(p, stmt, wit, (lambda cs: (lambda i: cs[i]))(tr.C)) == tr for tr in valid
    )
    secs["check"] = time.perf_counter() - t2
    status = "recovered" if all(checks.values()) else "inconsistent"
    return RecoveryResult(status, wit if status == "recovered" else None, layers, rejected, checks, partial, secs)
