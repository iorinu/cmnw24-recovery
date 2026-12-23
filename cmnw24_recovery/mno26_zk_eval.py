"""MNO26 §1.2 の HVZK 評価プロトコルを CMNW24 の実 opening proof に結合した候補実装。

目的:
    CMNW24 では hiding は目的になっていない（§2.1 "we do not require hiding"）。
    MNO26 は §1.1 で PCS を (statistically) hiding にできると主張するが、公開 chapter
    には具体パラメータが無く、実際に達成できているか判定できない。そこで CMNW24 の実装に
    §1.2 の次の追加を入れ、hiding（評価 transcript から witness が出なくなる）が達成でき
    そうかを調べる。

      1. 一様マスク h ← Z_q^L を取り、G^{-1}_rand で mask chain
         y_ℓ ← G^{-1}_rand(h), y_{j-1} ← G^{-1}_rand((I⊗A)y_j), w := (I⊗A)y_0（式 2）。
      2. w（と評価用 w_u := eval(h)）を送り、短い challenge c に対して z_j := y_j + c s_j。
      3. [BTT22] generalized rejection sampling（FSwA）で z の分布を witness 非依存にする。
      4. z_j は送らず、CMNW24 の実 opening proof（run_session/verify）で
         t'' = w + c t の opening（s'' = y + c s）の知識を示し succinctness を保つ。

    commitment 自体は §4 どおり決定的のまま（commitment のランダム化は
    randomized_commitment.py が別途扱う）。

再構成の選択（論文に無いので本実装のノブ。すべて明示して sweep する）:
    - 短い challenge c の空間（challenge_bits。既定 1-bit scalar は soundness が弱い）。
    - マスク Gaussian 幅 sigma、[BTT22] の M、opening proof のノルム上限 beta_open。

注意: これは full version の MNO26 の構成・証明ではなく、公開 chapter から作った候補
モデルの監査である。beta_open を広げることによる binding/MSIS・soundness は未評価。
"""

from __future__ import annotations

import dataclasses
import math
import random

from .params import Params
from .scheme import (
    Statement,
    Witness,
    evaluate,
    make_instance,
    open_check,
    random_challenge,
    relation_holds,
    run_session,
    verify,
)
from .mno26_zk_fs import (
    ProgrammableOracle,
    Sha256Oracle,
    _statement_dict,
    outer_challenge,
    sample_mask_chain,
    sample_masked_chain_btt22,
)


def _default_beta_open(p: Params, sigma: float, challenge_bits: int,
                       tail: float = 13.0) -> int:
    """z = y + c s の ‖·‖_∞ を高確率で収める opening proof 用のノルム上限。

    sample_gaussian 系は ±tail·σ で打ち切るので ‖y‖_∞ ≤ ceil(tail·σ)。
    c ≤ 2^bits - 1、‖s‖_∞ ≤ beta0 なので、その和で上限を取る。
    """
    c_max = (1 << challenge_bits) - 1
    return int(math.ceil(tail * sigma)) + c_max * p.beta0


def _open_params(p: Params, beta_open: int) -> Params:
    """opening proof 検証用に beta だけ広げた Params（他フィールドは据え置き）。"""
    return dataclasses.replace(p, beta=beta_open)


def _combine(a: list[int], c: int, b: list[int], q: int) -> list[int]:
    """(a + c·b) mod q。長さは一致している前提。"""
    return [(a[i] + c * b[i]) % q for i in range(len(a))]


def derive_masked_instance(p: Params, stmt: Statement, wit: Witness,
                           proof: dict) -> dict:
    """proof（prove か simulate の出力）から派生 statement/witness を作る。

    t'' = w + c t, u'' = w_u + c u, f'' = h + c f, s'' = z = y + c s。
    これらが拡大 beta_open の下で CMNW の関係 R を満たすことを後段で検査する。
    """
    q = p.q
    w, w_u, c = proof["w"], proof["w_u"], proof["c"]
    beta_open = proof["beta_open"]
    p_open = _open_params(p, beta_open)
    t2 = _combine(w, c, stmt.t, q)
    u2 = _combine(w_u, c, stmt.u, q)
    stmt2 = Statement(A=stmt.A, t=t2, X=stmt.X, u=u2)
    # witness は honest（z と f''）があるときだけ構成する
    wit2 = None
    if "z" in proof and "h" in proof:
        f2 = _combine(proof["h"], c, wit.f, q) if wit is not None else None
        if f2 is not None:
            wit2 = Witness(s=[list(zj) for zj in proof["z"]], f=f2)
    return {"p_open": p_open, "stmt": stmt2, "wit": wit2, "t2": t2, "u2": u2}


def zk_eval_prove(p: Params, stmt: Statement, wit: Witness, sigma: float,
                  rng: random.Random, *, M: float, challenge_bits: int = 1,
                  beta_open: int | None = None, oracle=None,
                  max_attempts: int = 100_000) -> dict:
    """§1.2 の honest prover。z_j は送らず実 opening proof（run_session）を返す。"""
    if oracle is None:
        oracle = Sha256Oracle()
    if beta_open is None:
        beta_open = _default_beta_open(p, sigma, challenge_bits)
    # 1-3. mask chain + z_j=y_j+c s_j + [BTT22] rejection（全層検査）
    chain = sample_masked_chain_btt22(
        p, stmt.A, stmt.t, wit.s, sigma, rng, M=M,
        challenge_bits=challenge_bits, oracle=oracle, stmt=stmt,
        mode="all", max_attempts=max_attempts)
    h, y, z, w, c = chain["h"], chain["y"], chain["z"], chain["w"], chain["c"]
    w_u = evaluate(p, stmt.X, h)  # 評価用 first message（マスクの eval、f は漏れない）
    proof_core = {
        "w": w, "w_u": w_u, "c": c, "beta_open": beta_open,
        "attempts": chain["attempts"],
        "acceptance_probability": chain["acceptance_probability"],
        "h": h, "z": z,  # 監査用（公開 proof では opening に圧縮される）
    }
    # 4. z_j を送らず、t''=w+c t の opening を実 CMNW opening proof で示す
    d = derive_masked_instance(p, stmt, wit, proof_core)
    tr = run_session(d["p_open"], d["stmt"], d["wit"],
                     challenge_fn=lambda i: random_challenge(d["p_open"], rng))
    proof_core["opening"] = tr
    return proof_core


def zk_eval_verify(p: Params, stmt: Statement, proof: dict, *,
                   challenge_bits: int = 1, oracle=None) -> tuple[bool, str]:
    """検証者: c を w から再計算し、t''=w+c t の opening proof を verify する。"""
    # simulator が RO を program していればそれを使う（ROM の慣例）
    if proof.get("oracle") is not None:
        oracle = proof["oracle"]
    elif oracle is None:
        oracle = Sha256Oracle()
    for key in ("w", "w_u", "beta_open", "opening"):
        if key not in proof:
            return False, f"proof missing {key}"
    w, w_u = proof["w"], proof["w_u"]
    if len(w) != p.dims()["t"] or len(w_u) != len(stmt.u):
        return False, "w / w_u length"
    # Fiat-Shamir: challenge は w から決まる（prove と同じ outer_challenge）
    c = outer_challenge(oracle, p, stmt, w, challenge_bits)
    p_open = _open_params(p, proof["beta_open"])
    t2 = _combine(w, c, stmt.t, p.q)
    u2 = _combine(w_u, c, stmt.u, p.q)
    stmt2 = Statement(A=stmt.A, t=t2, X=stmt.X, u=u2)
    return verify(p_open, stmt2, proof["opening"])


def zk_eval_simulate(p: Params, stmt: Statement, sigma: float,
                     rng: random.Random, *, challenge_bits: int = 1,
                     beta_open: int | None = None, oracle=None,
                     max_attempts: int = 100_000) -> dict:
    """witness を使わない HVZK simulator。

    新鮮な mask chain y'（top syndrome h'）を引き、s''=y', f''=h', t''=(I⊗A)y'_0
    とする。c を選び w := t'' - c t, w_u := eval(h') - c u と置けば t''=w+c t・
    u''=w_u+c u が成り立つ。H(stmt, w) = c を program して FS を合わせる。
    """
    if beta_open is None:
        beta_open = _default_beta_open(p, sigma, challenge_bits)
    if oracle is None:
        oracle = ProgrammableOracle()
    q = p.q
    chain = sample_mask_chain(p, stmt.A, sigma, rng)
    h2, y2, w2 = chain["h"], chain["y"], chain["w"]  # w2 = (I⊗A)y'_0 = t''
    # challenge を選ぶ（honest と同じ空間）。ここでは再現のため rng から。
    c = rng.randrange(1 << challenge_bits)
    w = _combine(w2, (-c) % q, stmt.t, q)        # w = t'' - c t
    u2 = evaluate(p, stmt.X, h2)                  # u'' = eval(h') = eval(f'')
    w_u = _combine(u2, (-c) % q, stmt.u, q)       # w_u = u'' - c u
    # FS を合わせる: programmable oracle に H("outer", stmt, w) = c を仕込む
    oracle.program("outer", _statement_dict(p, stmt), w,
                   bits=challenge_bits, value=c)
    p_open = _open_params(p, beta_open)
    stmt2 = Statement(A=stmt.A, t=w2, X=stmt.X, u=u2)
    wit2 = Witness(s=[list(yj) for yj in y2], f=list(h2))
    tr = run_session(p_open, stmt2, wit2,
                     challenge_fn=lambda i: random_challenge(p_open, rng))
    return {"w": w, "w_u": w_u, "c": c, "beta_open": beta_open,
            "opening": tr, "simulated": True, "oracle": oracle}


# ---------------------------------------------------------------------------
# 監査（hiding が達成できそうか）
# ---------------------------------------------------------------------------

def completeness_audit(p: Params, *, sigma: float, M: float, sessions: int,
                       seed: int = 0, challenge_bits: int = 1,
                       beta_open: int | None = None) -> dict:
    """N セッションで honest proof が verify を通るか。受理数と平均試行数を返す。"""
    rng = random.Random(seed)
    accepted = 0
    attempts = []
    reasons: list[str] = []
    for _ in range(sessions):
        stmt, wit = make_instance(p, rng)
        proof = zk_eval_prove(p, stmt, wit, sigma, rng, M=M,
                              challenge_bits=challenge_bits, beta_open=beta_open)
        attempts.append(proof["attempts"])
        ok, reason = zk_eval_verify(p, stmt, proof, challenge_bits=challenge_bits)
        accepted += int(ok)
        if not ok:
            reasons.append(reason)
    return {
        "sessions": sessions, "accepted": accepted,
        "mean_attempts": sum(attempts) / len(attempts) if attempts else 0.0,
        "acceptance_rate": (len(attempts) / sum(attempts)) if sum(attempts) else 0.0,
        "reasons": reasons[:5],
        "sigma": sigma, "M": M, "challenge_bits": challenge_bits,
    }


def _estimate_s0_from_responses(samples: list[tuple[int, list[int]]],
                                dim: int) -> list[float]:
    """pessimistic 攻撃: (c_j, z0_j) から s_0 を最小二乗推定する。

    z0_j = y0_j + c_j s_0。y0 は平均 0 近傍の Gaussian（rejection が無ければ）。
    各座標 k について s0_k ≈ (Σ_j c_j z0_j,k) / (Σ_j c_j^2)（正規方程式）。
    rejection sampling が効いていれば y0 の平均が c_j s_0 を打ち消し、推定は 0 に寄る。
    """
    denom = sum(c * c for c, _ in samples)
    if denom == 0:
        return [0.0] * dim
    est = [0.0] * dim
    for c, z0 in samples:
        for k in range(dim):
            est[k] += c * z0[k]
    return [e / denom for e in est]


def leak_estimation_audit(p: Params, *, sigma: float, M: float, sessions: int,
                          seed: int = 0, challenge_bits: int = 1,
                          max_attempts: int = 100_000) -> dict:
    """固定 statement で z_0 を pessimistic に全開示したときの s_0 推定誤差。

    同じ (stmt, wit) に対し sessions 回マスクして z_0 = y_0 + c s_0 を集め、
    正規方程式で s_0 を推定する。BTT22 rejection ありと無し（M=1 比較）で、
    推定誤差 ‖est - s_0‖ を比べる。rejection が hiding に効けば誤差は大きいまま。
    """
    rng = random.Random(seed)
    stmt, wit = make_instance(p, rng)
    s0 = wit.s[0]
    dim = len(s0)
    oracle = Sha256Oracle()
    with_reject: list[tuple[int, list[int]]] = []
    no_reject: list[tuple[int, list[int]]] = []
    for _ in range(sessions):
        # rejection あり（M 指定）
        ch = sample_masked_chain_btt22(
            p, stmt.A, stmt.t, wit.s, sigma, rng, M=M,
            challenge_bits=challenge_bits, oracle=oracle, stmt=stmt,
            mode="all", max_attempts=max_attempts)
        with_reject.append((ch["c"], ch["z"][0]))
        # rejection 無し（M=1 の最初の 1 本を即採用＝素朴なマスクのみ）
        ch0 = sample_mask_chain(p, stmt.A, sigma, rng)
        c0 = outer_challenge(oracle, p, stmt, ch0["w"], challenge_bits)
        z0_norej = [yy + c0 * ss for yy, ss in zip(ch0["y"][0], s0)]
        no_reject.append((c0, z0_norej))

    est_r = _estimate_s0_from_responses(with_reject, dim)
    est_n = _estimate_s0_from_responses(no_reject, dim)

    def _err(est: list[float]) -> float:
        # s_0 を [-q/2, q/2) に lift して比較（mod q の最小代表）
        half = p.q / 2.0
        lifted = [(x + half) % p.q - half for x in s0]
        return math.sqrt(sum((e - t) ** 2 for e, t in zip(est, lifted)))

    half = p.q / 2.0
    s0_l2 = math.sqrt(sum(((x + half) % p.q - half) ** 2 for x in s0))
    return {
        "sessions": sessions, "sigma": sigma, "M": M,
        "challenge_bits": challenge_bits,
        "s0_norm_inf": max(abs(x) for x in s0),
        "s0_norm_l2": s0_l2,            # 「推定を 0 と置いた」ときの誤差基準
        "estimate_error": _err(est_r),  # rejection あり（hiding なら s0_l2 に近づく）
        "no_reject_error": _err(est_n), # rejection 無し（leak なら 0 に近づく）
        "est_with_reject": [round(x, 3) for x in est_r],
        "est_no_reject": [round(x, 3) for x in est_n],
    }


# ---------------------------------------------------------------------------
# proof サイズ（informational）
# ---------------------------------------------------------------------------

def _opening_proof_bits(p_open: Params, tr) -> int:
    """opening proof（run_session の Transcript）の素朴なビット数。

    注意: ここでの opening proof は CMNW の対話プロトコル 1 セッション分であり、
    CMNW の再帰的に圧縮された succinct proof そのものではない。サイズは目安。
    """
    q_bits = max(1, math.ceil(math.log2(p_open.q)))
    bits = 0
    for i in range(len(tr.y)):
        by = p_open.beta_y(i)
        y_bits = max(1, math.ceil(math.log2(2 * by + 1)))
        bits += len(tr.y[i]) * y_bits + len(tr.v[i]) * q_bits
    for C in tr.C:
        bits += sum(len(row) for row in C)  # {0,1} なので 1 bit/成分
    return bits


def _explicit_z_bits(p_open: Params, z: list[list[int]], w: list[int]) -> int:
    """z_j を明示送信したときの素朴なビット数（比較用）。"""
    q_bits = max(1, math.ceil(math.log2(p_open.q)))
    z_bits = max(1, math.ceil(math.log2(2 * p_open.beta0 + 1)))
    return sum(len(zj) * z_bits for zj in z) + len(w) * q_bits


# ---------------------------------------------------------------------------
# run_audit（σ/M を sweep して記録する）
# ---------------------------------------------------------------------------

def run_audit(p: Params, *, sigmas: list[float], Ms: list[float],
              leak_sessions: int = 200, cost_sessions: int = 16,
              seed: int = 7, challenge_bits: int = 1,
              max_attempts: int = 20_000) -> dict:
    """hiding（leak 推定）・完全性・受理率・proof サイズを (σ,M) 格子で記録する。"""
    import platform
    rows = []
    for sigma in sigmas:
        for M in Ms:
            row: dict = {"sigma": sigma, "M": M}
            # hiding: leak 推定（rej なし vs あり）
            try:
                leak = leak_estimation_audit(
                    p, sigma=sigma, M=M, sessions=leak_sessions, seed=seed,
                    challenge_bits=challenge_bits, max_attempts=max_attempts)
                row.update({
                    "no_reject_error": leak["no_reject_error"],
                    "reject_error": leak["estimate_error"],
                    "s0_norm_l2": leak["s0_norm_l2"],
                    "hiding_ratio": (leak["estimate_error"]
                                     / max(leak["no_reject_error"], 1e-9)),
                })
            except RuntimeError:
                row["leak"] = "rejected_too_strict"
            # 完全性・受理率・proof サイズ
            try:
                rng = random.Random(seed + 1)
                accepted = 0
                attempts: list[int] = []
                op_bits = ex_bits = None
                for _ in range(cost_sessions):
                    stmt, wit = make_instance(p, rng)
                    proof = zk_eval_prove(
                        p, stmt, wit, sigma, rng, M=M,
                        challenge_bits=challenge_bits, max_attempts=max_attempts)
                    attempts.append(proof["attempts"])
                    ok, _ = zk_eval_verify(p, stmt, proof,
                                           challenge_bits=challenge_bits)
                    accepted += int(ok)
                    if op_bits is None:
                        p_open = _open_params(p, proof["beta_open"])
                        op_bits = _opening_proof_bits(p_open, proof["opening"])
                        ex_bits = _explicit_z_bits(p_open, proof["z"], proof["w"])
                row.update({
                    "accepted": accepted, "cost_sessions": cost_sessions,
                    "mean_attempts": sum(attempts) / len(attempts),
                    "acceptance_rate": len(attempts) / sum(attempts),
                    "opening_proof_bits": op_bits,
                    "explicit_z_bits": ex_bits,
                })
            except RuntimeError:
                row["cost"] = "rejected_too_strict"
            rows.append(row)
    return {
        "params": {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa,
                   "tau": p.tau, "ell": p.ell, "delta": p.delta,
                   "beta0": p.beta0, "L": p.L},
        "config": {"sigmas": sigmas, "Ms": Ms, "leak_sessions": leak_sessions,
                   "cost_sessions": cost_sessions, "seed": seed,
                   "challenge_bits": challenge_bits, "max_attempts": max_attempts},
        "host": platform.platform(), "python": platform.python_version(),
        "rows": rows,
        "notes": [
            "commitment は §4 どおり決定的。§1.2 の mask chain+BTT22+実 opening proof を結合した候補。",
            "leak 推定は z_0 を pessimistic に全開示した最小二乗攻撃。reject_error が s0_norm_l2 に近いほど hiding。",
            "opening proof は run_session 1 セッション分で CMNW の再帰圧縮 succinct proof そのものではない。サイズは目安。",
            "1-bit challenge は soundness が弱い。beta_open 拡大による binding/MSIS は未評価。full version の証明ではない。",
        ],
    }


def _main(argv: list[str] | None = None) -> int:
    import argparse
    import json
    import os
    from .randomized_commitment import preset_params

    ap = argparse.ArgumentParser(
        description="MNO26 §1.2 masked CMNW (実 opening proof 結合) の hiding 監査")
    ap.add_argument("--preset", choices=("toy", "toy31", "toy61"), default="toy31")
    ap.add_argument("--sigmas", default="4,6,8")
    ap.add_argument("--Ms", default="2,5,10")
    ap.add_argument("--leak-sessions", type=int, default=200)
    ap.add_argument("--cost-sessions", type=int, default=16)
    ap.add_argument("--challenge-bits", type=int, default=1)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--max-attempts", type=int, default=20_000)
    ap.add_argument("--out", default=None, help="結果 JSON の保存先（既存は上書きしない）")
    args = ap.parse_args(argv)

    p = preset_params(args.preset)
    sigmas = [float(x) for x in args.sigmas.split(",")]
    Ms = [float(x) for x in args.Ms.split(",")]
    res = run_audit(p, sigmas=sigmas, Ms=Ms, leak_sessions=args.leak_sessions,
                    cost_sessions=args.cost_sessions, seed=args.seed,
                    challenge_bits=args.challenge_bits,
                    max_attempts=args.max_attempts)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    if args.out:
        if os.path.exists(args.out):
            raise SystemExit(f"既存ファイルは上書きしない: {args.out}")
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, ensure_ascii=False, indent=2)
        print(f"saved: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
