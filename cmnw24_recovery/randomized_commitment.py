"""決定的 G^{-1} を G^{-1}_rand に置き換えた randomized commitment の toy 監査。

論文 §1.2 の ZK/masking sketch は、一様マスク h から

    y_l     <- G^{-1}_rand(h)
    y_{j-1} <- G^{-1}_rand((I ⊗ A) y_j)
    w       := (I_κ ⊗ A) y_0

を作る。ここでは mask を commitment 自体に流用するのではなく、CMNW24 §4 の
commitment の各層 s_j = G^{-1}(...) を G^{-1}_rand(...) に置き換えた場合を扱う。

- mode="all": 全層を G^{-1}_rand でサンプルする（式(2)の連鎖と同じ形）。
- mode="top_only": s_l = G^{-1}_rand(f) だけをランダム化し、下位層は決定的な
  G^{-1} のままにする比較用モデル。

G^{-1}_rand(u) は、離散 Gaussian ρ_σ(x) = exp(-π (x/σ)^2) を各桁に独立に
掛けた分布を Gy = u (mod q) で条件付けたものとして実装する。gadget 行列は
block layout では出力座標ごとに独立な α 桁ブロックへ分解できるので、小規模 q
では各ブロックの mod q 条件付き分布を厳密に列挙できる。このモジュールは toy
専用であり、q^α が上限を超える場合は拒否する。乱数は再現用の random.Random で、
暗号用ではない。

確認する範囲:
1. commitment t の分布の全変動距離（hiding の toy 監査）。
2. randomized witness を使った基本対話プロトコルの transcript からの復元。
   commitment が hiding でも、base protocol は y_0 = s_0 と折り畳み層を送るため、
   十分大きなノルム上限で受理される限り witness を復元できることを確認する。

§1.2 の mask/rejection sampling や opening proof の ZK wrapper は実装しない。
"""

from __future__ import annotations

import argparse
import bisect
import cmath
import itertools
import json
import math
import platform
import random
import sys
import time
from dataclasses import replace
from pathlib import Path

from .binding import SearchConfig, canonical_collision_search, random_setup, write_new_json
from .field import is_prime
from .kron import apply_I_kron_M, gadget, gadget_inverse
from .params import Params
from .recovery import recover
from .scheme import (
    Statement,
    Witness,
    commit,
    evaluate,
    open_check,
    random_challenge,
    run_session,
    univariate_points,
    verify,
)

# 厳密列挙するブロック状態数 q^α と、t の同時分布の状態数 q^(κnτ) の上限。
# toy 監査用の安全弁であり、これを超えるパラメータは別方式のサンプラが必要。
MAX_BLOCK_STATES = 500_000
MAX_JOINT_TV_STATES = 1_000_000


def _IA(p: Params, A, v: list[int]) -> list[int]:
    return apply_I_kron_M(A, v, p.q)


def _deterministic_g_inv(p: Params, u: list[int]) -> list[int]:
    return gadget_inverse([x % p.q for x in u], p.n, p.alpha, p.delta,
                          p.gadget_layout)


def _max_abs(v) -> int:
    return max((abs(int(x)) for x in v), default=0)


def _params_dict(p: Params) -> dict:
    return {
        "q": p.q,
        "n": p.n,
        "r": p.r,
        "kappa": p.kappa,
        "tau": p.tau,
        "ell": p.ell,
        "delta": p.delta,
        "beta": p.beta,
        "alpha": p.alpha,
        "L": p.L,
        "beta0": p.beta0,
    }


def _check_sigma(sigma: float) -> float:
    if not isinstance(sigma, (int, float)) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("sigma は有限の正数")
    return float(sigma)


def _zmax(q: int, sigma: float) -> int:
    # ±12σ まで含めると exp(-π·144) 程度まで落ちる。q が小さく σ が大きい場合も
    # mod q の折り返しを十分含むよう z の範囲を広げる。
    return max(4, int(math.ceil(12.0 * sigma / q)) + 2)


def _mod_q_gaussian_weights(q: int, sigma: float) -> list[float]:
    """w[r] = Σ_{z∈Z} exp(-π ((r + q z)/σ)^2)（mod q に畳み込んだ重み）。"""
    sigma = _check_sigma(sigma)
    zmax = _zmax(q, sigma)
    weights = []
    for r in range(q):
        total = 0.0
        for z in range(-zmax, zmax + 1):
            y = r + q * z
            total += math.exp(-math.pi * (y / sigma) ** 2)
        weights.append(total)
    return weights


def _lift_distributions(q: int, sigma: float):
    """各剰余 r ∈ Z_q に対して、整数 y = r + q z の条件付き重みを返す。"""
    sigma = _check_sigma(sigma)
    zmax = _zmax(q, sigma)
    out = []
    for r in range(q):
        vals = []
        total = 0.0
        for z in range(-zmax, zmax + 1):
            y = r + q * z
            wt = math.exp(-math.pi * (y / sigma) ** 2)
            if wt > 0.0:
                vals.append((y, wt))
                total += wt
        if total <= 0.0:
            raise ValueError("離散 Gaussian の重みが 0 になった")
        cum = []
        acc = 0.0
        ys = []
        for y, wt in vals:
            acc += wt / total
            ys.append(y)
            cum.append(acc)
        cum[-1] = 1.0
        out.append((ys, cum))
    return out


class BlockGaussianSampler:
    """gadget ブロックごとに Gy = u (mod q) 条件付き離散 Gaussian をサンプルする。

    G は block layout では各出力座標に独立な α 桁ブロック（g = [1, δ, ..., δ^{α-1}]）
    へ分解できる。まず mod q の剰余ベクトルを条件付き重みで選び、次に同じ剰余に
    属する整数リフト r + q z を離散 Gaussian の重みで選ぶ。これにより
    D_{Z,σ}^{α} を g·y = u (mod q) で条件付けた分布に厳密に従う。
    """

    def __init__(self, p: Params, sigma: float):
        sigma = _check_sigma(sigma)
        self.p = p
        self.sigma = sigma
        q, delta, alpha = p.q, p.delta, p.alpha
        states = q ** alpha
        if states > MAX_BLOCK_STATES:
            raise ValueError(
                f"q^alpha = {states} が上限 {MAX_BLOCK_STATES} を超える。toy 用の厳密列挙は使えない"
            )
        w = _mod_q_gaussian_weights(q, sigma)
        pw = [pow(delta, a, q) for a in range(alpha)]
        by_u = [[] for _ in range(q)]
        totals = [0.0] * q
        for residues in itertools.product(range(q), repeat=alpha):
            wt = 1.0
            for x in residues:
                wt *= w[x]
            u = sum(pw[a] * residues[a] for a in range(alpha)) % q
            by_u[u].append((residues, wt))
            totals[u] += wt
        self.by_u = []
        for u in range(q):
            if totals[u] <= 0.0:
                raise ValueError("条件付き分布の正規化に失敗した")
            residues_list = []
            cum_list = []
            acc = 0.0
            for residues, wt in by_u[u]:
                acc += wt / totals[u]
                residues_list.append(residues)
                cum_list.append(acc)
            cum_list[-1] = 1.0
            self.by_u.append((residues_list, cum_list))
        # 各出力座標 u の条件付き分布の正規化定数 Z_u。
        # 密度監査でガウス重みの分母に使う。
        self.totals = list(totals)
        self.lifts = _lift_distributions(q, sigma)

    def sample_block(self, u: int, rng: random.Random) -> list[int]:
        residues_list, cum_list = self.by_u[u % self.p.q]
        idx = bisect.bisect_left(cum_list, rng.random())
        if idx >= len(residues_list):
            idx = len(residues_list) - 1
        residues = residues_list[idx]
        out = []
        for r in residues:
            ys, cum = self.lifts[r]
            j = bisect.bisect_left(cum, rng.random())
            if j >= len(ys):
                j = len(ys) - 1
            out.append(ys[j])
        return out

    def g_inv_rand(self, u: list[int], rng: random.Random) -> list[int]:
        p = self.p
        N, n, alpha = len(u), p.n, p.alpha
        out = [0] * (N * alpha)
        if p.gadget_layout == "block":
            if N % n:
                raise ValueError("u の長さが n の倍数でない")
            for m in range(N // n):
                base = m * n * alpha
                for k in range(n):
                    idx = m * n + k
                    ys = self.sample_block(u[idx], rng)
                    for a in range(alpha):
                        out[base + a * n + k] = ys[a]
        elif p.gadget_layout == "global":
            for idx in range(N):
                ys = self.sample_block(u[idx], rng)
                for a in range(alpha):
                    out[a * N + idx] = ys[a]
        else:
            raise ValueError(p.gadget_layout)
        return out


def g_inv_rand(p: Params, u: list[int], sigma: float, rng: random.Random,
               sampler: BlockGaussianSampler | None = None) -> list[int]:
    """G^{-1}_rand(u): Gy = u (mod q) を条件とする離散 Gaussian サンプル。"""
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    return sampler.g_inv_rand(u, rng)


def randomized_commit(p: Params, A, f: list[int], sigma: float,
                      rng: random.Random, mode: str = "all") -> tuple[list[int], list[list[int]]]:
    """G^{-1} を G^{-1}_rand に置き換えた commitment (t, s) を返す。

    mode="all"      : 全層を G^{-1}_rand でサンプルする。
    mode="top_only" : s_l だけ G^{-1}_rand、下位層は決定的な G^{-1}。
    """
    if len(f) != p.L:
        raise ValueError(f"|f| = {len(f)} ≠ L = {p.L}")
    if mode not in ("all", "top_only"):
        raise ValueError("mode は all か top_only")
    sampler = BlockGaussianSampler(p, sigma)
    s: list[list[int]] = [None] * (p.ell + 1)  # type: ignore[list-item]
    s[p.ell] = sampler.g_inv_rand(f, rng)
    for j in range(p.ell - 1, -1, -1):
        u = _IA(p, A, s[j + 1])
        if mode == "all":
            s[j] = sampler.g_inv_rand(u, rng)
        else:
            s[j] = _deterministic_g_inv(p, u)
    t = _IA(p, A, s[0])
    return t, s


def randomized_open_check(p: Params, A, t, f: list[int], s,
                          beta0: int | None = None) -> bool:
    """randomized opening の関係検査。beta0 省略時は観測した最大ノルムを上限にする。"""
    if beta0 is None:
        beta0 = max(1, _max_abs([x for layer in s for x in layer]))
    return open_check(replace(p, beta=beta0), A, t, f, s)


# ---- 厳密な commitment 分布（toy, n=1） ----
def block_residue_distribution(p: Params, sigma: float):
    """各 u ∈ Z_q に対する、g·y = u (mod q) 条件付きの剰余ベクトル分布。"""
    sigma = _check_sigma(sigma)
    q, delta, alpha = p.q, p.delta, p.alpha
    states = q ** alpha
    if states > MAX_BLOCK_STATES:
        raise ValueError(
            f"q^alpha = {states} が上限 {MAX_BLOCK_STATES} を超える"
        )
    w = _mod_q_gaussian_weights(q, sigma)
    pw = [pow(delta, a, q) for a in range(alpha)]
    by_u = [[] for _ in range(q)]
    totals = [0.0] * q
    for residues in itertools.product(range(q), repeat=alpha):
        wt = 1.0
        for x in residues:
            wt *= w[x]
        u = sum(pw[a] * residues[a] for a in range(alpha)) % q
        by_u[u].append((residues, wt))
        totals[u] += wt
    for u in range(q):
        if totals[u] <= 0.0:
            raise ValueError("条件付き分布の正規化に失敗した")
        by_u[u] = [(residues, wt / totals[u]) for residues, wt in by_u[u]]
    return by_u


def gaussian_transition_kernel(p: Params, A, by_u) -> list:
    """n=1 のときの 1 ブロック分の Gaussian 遷移カーネル。

    K[i][z][u] = E[exp(2π i z L_i(y)/q) | g·y = u]。
    L_i は A の行の i 番目の α 桁ブロックに対応する線形汎関数。
    """
    if p.n != 1:
        raise ValueError("厳密分布の監査は n=1 のみ対応")
    q, r, alpha = p.q, p.r, p.alpha
    row = A[0]
    coeffs = [[row[i * alpha + a] for a in range(alpha)] for i in range(r)]
    dist = [[[0.0] * q for _ in range(q)] for _ in range(r)]
    for u in range(q):
        for residues, prob in by_u[u]:
            for i in range(r):
                L = sum(coeffs[i][a] * residues[a] for a in range(alpha)) % q
                dist[i][u][L] += prob
    roots = [[cmath.exp(2j * math.pi * z * L / q) for L in range(q)]
             for z in range(q)]
    K = []
    for i in range(r):
        Ki = [[0j] * q for _ in range(q)]
        for u in range(q):
            du = dist[i][u]
            for z in range(q):
                rz = roots[z]
                val = 0j
                for L in range(q):
                    if du[L]:
                        val += du[L] * rz[L]
                Ki[z][u] = val
        K.append(Ki)
    return K


def deterministic_transition_kernel(p: Params, A) -> list:
    """決定的な G^{-1}（基数 δ の桁分解）を使う層の遷移カーネル。"""
    if p.n != 1:
        raise ValueError("厳密分布の監査は n=1 のみ対応")
    q, r, delta, alpha = p.q, p.r, p.delta, p.alpha
    row = A[0]
    coeffs = [[row[i * alpha + a] for a in range(alpha)] for i in range(r)]
    digits = []
    for u in range(q):
        x = u
        ds = []
        for _ in range(alpha):
            x, d = divmod(x, delta)
            ds.append(d)
        if x:
            raise ValueError("α 桁に収まらない")
        digits.append(ds)
    roots = [[cmath.exp(2j * math.pi * z * L / q) for L in range(q)]
             for z in range(q)]
    K = []
    for i in range(r):
        Ki = [[0j] * q for _ in range(q)]
        for u in range(q):
            L = sum(coeffs[i][a] * digits[u][a] for a in range(alpha)) % q
            for z in range(q):
                Ki[z][u] = roots[z][L]
        K.append(Ki)
    return K


def _transition(p: Params, marg, K, inv_roots):
    q, r = p.q, p.r
    N = len(marg)
    if N % r:
        raise ValueError("状態数が r で割り切れない")
    out = []
    for k in range(N // r):
        F = []
        for z in range(q):
            prod = 1.0 + 0j
            for i in range(r):
                probs = marg[k * r + i]
                Ki = K[i][z]
                M = sum(probs[u] * Ki[u] for u in range(q))
                prod *= M
            F.append(prod)
        probs = []
        for b in range(q):
            ir = inv_roots[b]
            val = sum(F[z] * ir[z] for z in range(q)) / q
            x = val.real
            if x < 0.0:
                x = 0.0
            probs.append(x)
        total = sum(probs)
        if total <= 0.0:
            raise ValueError("遷移後の確率が正規化できない")
        out.append([x / total for x in probs])
    return out


def _exact_t_marginals(p: Params, f: list[int], K_gauss, K_det,
                       mode: str):
    if len(f) != p.L:
        raise ValueError(f"|f| = {len(f)} ≠ L = {p.L}")
    q = p.q
    inv_roots = [[cmath.exp(-2j * math.pi * z * b / q) for z in range(q)]
                 for b in range(q)]
    marg = []
    for x in f:
        probs = [0.0] * q
        probs[x % q] = 1.0
        marg.append(probs)
    if mode == "all":
        for _ in range(p.ell + 1):
            marg = _transition(p, marg, K_gauss, inv_roots)
    elif mode == "top_only":
        marg = _transition(p, marg, K_gauss, inv_roots)
        for _ in range(p.ell):
            marg = _transition(p, marg, K_det, inv_roots)
    else:
        raise ValueError("mode は all か top_only")
    expected = p.kappa * p.n * p.tau
    if len(marg) != expected:
        raise AssertionError(f"t の次元 {len(marg)} ≠ {expected}")
    return marg


def _product_tv(m0, m1, q: int) -> float:
    m = len(m0)
    if m == 1:
        return 0.5 * sum(abs(a - b) for a, b in zip(m0[0], m1[0]))
    states = q ** m
    if states > MAX_JOINT_TV_STATES:
        raise ValueError(
            f"q^(κnτ) = {states} が上限 {MAX_JOINT_TV_STATES} を超える"
        )
    tv = 0.0
    for tup in itertools.product(range(q), repeat=m):
        p0 = 1.0
        p1 = 1.0
        for i, x in enumerate(tup):
            p0 *= m0[i][x]
            p1 *= m1[i][x]
        tv += abs(p0 - p1)
    return 0.5 * tv


def exact_t_distribution(p: Params, A, f: list[int], sigma: float,
                         mode: str = "all"):
    """t = (I⊗A)y_0 の座標ごとの周辺分布を厳密計算する（n=1, toy）。"""
    if p.n != 1:
        raise ValueError("厳密分布の監査は n=1 のみ対応")
    by_u = block_residue_distribution(p, sigma)
    K_gauss = gaussian_transition_kernel(p, A, by_u)
    K_det = deterministic_transition_kernel(p, A) if mode == "top_only" else None
    return _exact_t_marginals(p, f, K_gauss, K_det, mode)


def exact_commitment_tv(p: Params, A, f0: list[int], f1: list[int],
                        sigma: float, mode: str = "all") -> tuple[float, dict]:
    """2 つのメッセージの randomized commitment 分布の全変動距離（toy, n=1）。"""
    if p.n != 1:
        raise ValueError("厳密分布の監査は n=1 のみ対応")
    by_u = block_residue_distribution(p, sigma)
    K_gauss = gaussian_transition_kernel(p, A, by_u)
    K_det = deterministic_transition_kernel(p, A) if mode == "top_only" else None
    m0 = _exact_t_marginals(p, f0, K_gauss, K_det, mode)
    m1 = _exact_t_marginals(p, f1, K_gauss, K_det, mode)
    tv = _product_tv(m0, m1, p.q)
    info = {
        "mode": mode,
        "sigma": float(sigma),
        "output_len": len(m0),
        "marginal_tvs": [
            0.5 * sum(abs(a - b) for a, b in zip(a0, a1))
            for a0, a1 in zip(m0, m1)
        ],
        "tv": tv,
    }
    return tv, info


def deterministic_commitment_tv(p: Params, A, f0: list[int],
                                f1: list[int]) -> tuple[float, dict]:
    """決定的 commitment の TV（異なる t なら 1）。"""
    t0, _ = commit(p, A, f0)
    t1, _ = commit(p, A, f1)
    tv = 0.0 if t0 == t1 else 1.0
    return tv, {"t0": t0, "t1": t1, "tv": tv}


def optimal_binary_decoder_from_t(tv: float) -> dict:
    """commitment t だけを使う 2 メッセージ識別器の最適成功確率を TV から出す。

    等確率の f0/f1 仮説では、最適識別成功確率は (1 + TV(D0, D1))/2、
    ランダム推測 1/2 からの優位は TV/2。TV が小さいほど t から f を
    「解読」しにくいことを表す。
    """
    if not math.isfinite(tv) or tv < -1e-9 or tv > 1.0 + 1e-9:
        raise ValueError("TV は [0,1] の有限値")
    tv_clamped = min(1.0, max(0.0, float(tv)))
    return {
        "tv": tv_clamped,
        "random_guess_success": 0.5,
        "optimal_success_probability": 0.5 * (1.0 + tv_clamped),
        "advantage_over_random_guess": 0.5 * tv_clamped,
        "scope": "t のみを与えた等確率 2 メッセージ仮説の Bayes 識別。TV の定義から算出。",
    }


def message_pair_hiding_audit(p: Params, A, f0: list[int],
                              pairs: list[tuple[str, list[int]]],
                              sigma: float, mode: str = "all") -> dict:
    """複数メッセージ対の exact commitment TV と最適識別確率をまとめる。"""
    if not pairs:
        raise ValueError("メッセージ対が空")
    rows = []
    for label, f1 in pairs:
        if len(f1) != len(f0):
            raise ValueError("f1 の長さが f0 と違う")
        tv, info = exact_commitment_tv(p, A, f0, f1, sigma, mode=mode)
        rows.append({
            "label": label,
            "f1": list(f1),
            "tv": tv,
            "marginal_tvs": info["marginal_tvs"],
            "decoding": optimal_binary_decoder_from_t(tv),
        })
    max_row = max(rows, key=lambda row: row["tv"])
    return {
        "sigma": float(sigma),
        "mode": mode,
        "pairs_tested": len(rows),
        "max_tv": max_row["tv"],
        "mean_tv": sum(row["tv"] for row in rows) / len(rows),
        "max_pair": max_row["label"],
        "results": rows,
        "scope": (
            "n=1 の toy で複数メッセージ対の t 分布 TV を厳密計算。"
            "最適識別確率は (1+TV)/2。ペアを網羅した証明ではない。"
        ),
    }


# ---- 反復 transcript からの復元監査 ----
def transcript_recovery_audit(p: Params, A, f: list[int], sigma: float,
                              *, mode: str = "all", sessions: int = 32,
                              seed: int = 0, session_seed: int = 1,
                              x: int = 12345,
                              beta: int | None = None) -> dict:
    """randomized witness で base 対話プロトコルを走らせ、復元を確認する。

    ノルム上限 beta を省略した場合は、サンプルした witness の最大ノルムを
    経験的な上限として使う。元の β0（決定的な桁用）で何件受理されるかも併記する。
    """
    if mode not in ("all", "top_only"):
        raise ValueError("mode は all か top_only")
    rng = random.Random(seed)
    t, s = randomized_commit(p, A, f, sigma, rng, mode=mode)
    norms = [_max_abs(layer) for layer in s]
    beta_used = max(1, max(norms)) if beta is None else int(beta)
    p_accept = replace(p, beta=beta_used)
    if p.tau == 1:
        X = univariate_points(p_accept, x % p.q)
    else:
        xrng = random.Random(seed ^ 0x5EED)
        X = [[[xrng.randrange(p.q) for _ in range(p.r * p.tau)]
              for _ in range(p.tau)] for _ in range(p.ell + 1)]
    u = evaluate(p_accept, X, f)
    stmt = Statement(A=A, t=t, X=X, u=u)
    wit = Witness(s=s, f=f)
    algebra_holds = open_check(p_accept, A, t, f, s) and evaluate(p_accept, X, f) == u
    session_rng = random.Random(session_seed)
    transcripts = [
        run_session(p_accept, stmt, wit,
                    lambda _i: random_challenge(p_accept, session_rng))
        for _ in range(sessions)
    ]
    accepted = 0
    rejected_reasons: dict[str, int] = {}
    for tr in transcripts:
        ok, reason = verify(p_accept, stmt, tr)
        if ok:
            accepted += 1
        else:
            rejected_reasons[reason] = rejected_reasons.get(reason, 0) + 1
    accepted_original = sum(verify(p, stmt, tr)[0] for tr in transcripts)
    res = recover(p_accept, stmt, transcripts)
    if res.witness is not None:
        truth = {
            "f_equal": res.witness.f == f,
            "s_equal": [a == b for a, b in zip(res.witness.s, s)],
        }
    else:
        truth = {
            "partial_s_equal": [
                None if got is None else got == want
                for got, want in zip(res.partial.get("s", []), s)
            ]
        }
    return {
        "sigma": float(sigma),
        "mode": mode,
        "sessions": sessions,
        "seed": seed,
        "session_seed": session_seed,
        "beta_original": p.beta0,
        "beta_used": beta_used,
        "witness_norms": norms,
        "algebra_holds": algebra_holds,
        "accepted": accepted,
        "rejected": sessions - accepted,
        "rejected_reasons": rejected_reasons,
        "accepted_under_original_beta": accepted_original,
        "recovery": {
            "status": res.status,
            "layers": [layer.__dict__ for layer in res.layers],
            "rejected": res.rejected,
            "checks": res.checks,
            "seconds": res.seconds,
        },
        "truth": truth,
    }


def shift_attack_audit(p: Params, A, f0: list[int], f1: list[int],
                       sigma: float, *, mode: str = "all",
                       seed: int = 0) -> dict:
    """§8.4 の単一ベクトル mask shift を all-layer G^{-1}_rand に移植した場合の検査。

    単一ベクトル mask 型 t' = (I⊗A)(s_0 + y) では、f_0 の witness に対して
    y' = y + s_0(f_0) - s_0(f_1) とずらすと f_1 の二重 opening が作れるが、
    all-layer 版は各層の関係 G s_j = (I⊗A)s_{j+1} も検査するため、最下層だけを
    f_0 の randomized witness に差し替えた混合 witness は受理されない。
    """
    rng = random.Random(seed)
    t, s = randomized_commit(p, A, f0, sigma, rng, mode=mode)
    _, s1 = commit(p, A, f1)
    norms = [_max_abs(layer) for layer in s]
    beta = max(1, max(norms))
    mixed = [list(s[0])] + [list(layer) for layer in s1[1:]]
    original_ok = randomized_open_check(p, A, t, f0, s, beta0=beta)
    mixed_ok = randomized_open_check(p, A, t, f1, mixed, beta0=beta)
    g_bottom = gadget(s[0], p.n, p.alpha, p.delta, p.q, p.gadget_layout)
    rhs = _IA(p, A, s1[1])
    return {
        "sigma": float(sigma),
        "mode": mode,
        "seed": seed,
        "beta_used": beta,
        "t": t,
        "original_accepted": original_ok,
        "mixed_witness_accepted": mixed_ok,
        "bottom_relation_matches_f1": g_bottom == rhs,
        "shift_attack_blocked": original_ok and not mixed_ok,
    }


def binding_inheritance_audit(p: Params, A, *,
                              max_candidates: int = 20000,
                              time_limit: float = 5.0) -> dict:
    """all-layer G^{-1}_rand は base relation の binding を継承することを確認する。

    randomized commitment の受理条件は、拡大した β の下での base relation
    open_check と同じである。したがって base の canonical collision が toy に
    存在すれば、randomized 版も同じ 2 opening を受理する（randomization が
    新たに作った衝突ではない）。
    """
    cfg = SearchConfig(max_candidates=max_candidates, time_limit=time_limit,
                       order="lex")
    res = canonical_collision_search(p, A, cfg)
    if res.get("status") != "found":
        return {"status": res.get("status"), "candidates_tried": res.get("candidates_tried")}
    claim = res["claim"]
    t = claim["t"]
    op0, op1 = claim["opening0"], claim["opening1"]
    w0, w1 = op0.witness(), op1.witness()
    norms = [_max_abs([x for layer in w.s for x in layer]) for w in (w0, w1)]
    beta = max(1, max(norms))
    p_beta = replace(p, beta=beta)
    base_ok = [
        open_check(p_beta, A, t, w0.f, w0.s),
        open_check(p_beta, A, t, w1.f, w1.s),
    ]
    rand_ok = [
        randomized_open_check(p, A, t, w0.f, w0.s, beta0=beta),
        randomized_open_check(p, A, t, w1.f, w1.s, beta0=beta),
    ]
    return {
        "status": "found",
        "t": t,
        "beta_used": beta,
        "f0": w0.f,
        "f1": w1.f,
        "base_open_accepted": base_ok,
        "randomized_open_accepted": rand_ok,
        "inherits_base_collision": all(base_ok) and all(rand_ok),
        "candidates_tried": res.get("candidates_tried"),
        "scope": "toy base canonical collision; hiding 化が作った衝突ではない",
    }


def run_audit(p: Params, *, a_seed: int = 0,
              sigmas: list[float] | None = None,
              modes: tuple[str, ...] = ("all", "top_only"),
              message_seed: int = 0, sessions: int = 32,
              recovery_seed: int = 0, include_recovery: bool = True) -> dict:
    """hiding TV と transcript 復元をまとめて監査する。"""
    started = time.perf_counter()
    A = random_setup(p, a_seed).A_list()
    if sigmas is None:
        sigmas = [p.delta * 0.5, p.delta * 1.0, p.delta * 1.5, p.delta * 2.0]
    f0 = [0] * p.L
    f1 = [0] * p.L
    f1[0] = 1
    mrng = random.Random(message_seed)
    f_rec = [mrng.randrange(p.q) for _ in range(p.L)]
    pair_messages: list[tuple[str, list[int]]] = []
    for j in range(min(p.L, 16)):
        unit = [0] * p.L
        unit[j] = 1
        pair_messages.append((f"unit_{j}", unit))
    pair_rng = random.Random(message_seed ^ 0x5A17)
    for i in range(4):
        rand_f1 = [pair_rng.randrange(p.q) for _ in range(p.L)]
        if rand_f1 == f0:
            rand_f1[0] = (rand_f1[0] + 1) % p.q
        pair_messages.append((f"random_{i}", rand_f1))
    det_tv, det_info = deterministic_commitment_tv(p, A, f0, f1)
    binding_inheritance = binding_inheritance_audit(p, A)
    rows = []
    for sigma in sigmas:
        for mode in modes:
            tv, info = exact_commitment_tv(p, A, f0, f1, sigma, mode=mode)
            row = {
                "sigma": float(sigma),
                "mode": mode,
                "hiding_tv": tv,
                "hiding_info": info,
                "optimal_binary_decoder_from_t": optimal_binary_decoder_from_t(tv),
                "message_pair_hiding": message_pair_hiding_audit(
                    p, A, f0, pair_messages, sigma, mode=mode,
                ),
                "shift_attack": shift_attack_audit(
                    p, A, f0, f1, sigma, mode=mode, seed=recovery_seed,
                ),
            }
            if include_recovery:
                row["recovery_audit"] = transcript_recovery_audit(
                    p, A, f_rec, sigma, mode=mode, sessions=sessions,
                    seed=recovery_seed, session_seed=recovery_seed + 1,
                )
            rows.append(row)
    return {
        "status": "toy_randomized_commitment_audit",
        "params": _params_dict(p),
        "setup": {"kind": "random_setup", "seed": a_seed, "A": A},
        "messages": {"f0": f0, "f1": f1, "f_recovery": f_rec},
        "deterministic_baseline": {
            **det_info,
            "decoding": optimal_binary_decoder_from_t(det_tv),
        },
        "message_pairs": [
            {"label": label, "f1": f1} for label, f1 in pair_messages
        ],
        "binding_inheritance": binding_inheritance,
        "results": rows,
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "elapsed_seconds": round(time.perf_counter() - started, 6),
        },
        "scope": (
            "CMNW24 §4 commitment の G^{-1} を G^{-1}_rand に置き換えた toy モデルの監査。"
            "exact TV は n=1, q^α が列挙可能な小規模に限る。"
            "§1.2 の mask/rejection sampling や ZK wrapper は実装していない。"
        ),
        "caveats": [
            "論文のパラメータ・安全性主張の検証ではない。toy の観測である。",
            "G^{-1}_rand は ρ_σ(x)=exp(-π(x/σ)^2) の離散 Gaussian を Gy=u (mod q) で条件付けたもの。",
            "exact TV は mod q の剰余分布を全列挙し、±12σ 程度の裾を打ち切って計算する。",
            "乱数は再現用の random.Random で、暗号用ではない。",
            "commitment t が hiding でも、base protocol の y_0=s_0 と折り畳み層から witness は復元されうる。",
            "message_pair_hiding は toy の複数メッセージ対の exact TV と Bayes 識別確率 (1+TV)/2 の観測であり、全メッセージ・実パラメータの証明ではない。",
            "元のノルム上限 β0 のままでは randomized witness が拒否される場合がある。",
            "all-layer G^{-1}_rand は base relation の binding を継承する。toy の base collision は randomized 版でも受理され、hiding 化が新たに作った衝突ではない。",
            "shift_attack は単一ベクトル mask 型の攻撃を all-layer 版の混合 witness に移植した検査であり、受理されないことを確認する。",
            "§1.2 の一様 h/rejection sampling/ZK wrapper は未実装であり、transcript の ZK や論文パラメータでの hiding は確認していない。",
        ],
    }


def preset_params(name: str) -> Params:
    if name == "toy":
        return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
    if name == "toy31":
        return Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)
    if name == "toy61":
        return Params(q=61, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)
    raise ValueError(f"未知の preset: {name}")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.randomized_commitment",
        description="G^{-1}_rand に置き換えた commitment の hiding/復元 toy 監査",
    )
    ap.add_argument("--preset", choices=("toy", "toy31", "toy61"), default="toy")
    ap.add_argument("--q", type=int, default=None)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--r", type=int, default=None)
    ap.add_argument("--kappa", type=int, default=None)
    ap.add_argument("--tau", type=int, default=None)
    ap.add_argument("--ell", type=int, default=None)
    ap.add_argument("--delta", type=int, default=None)
    ap.add_argument("--beta", type=int, default=None)
    ap.add_argument("--sigmas", default=None,
                    help="カンマ区切りの sigma 列（省略時は delta の 0.5,1,1.5,2 倍）")
    ap.add_argument("--modes", default="all,top_only")
    ap.add_argument("--a-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--sessions", type=int, default=32)
    ap.add_argument("--recovery-seed", type=int, default=0)
    ap.add_argument("--no-recovery", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    base = preset_params(args.preset)
    overrides = {
        "q": args.q, "n": args.n, "r": args.r, "kappa": args.kappa,
        "tau": args.tau, "ell": args.ell, "delta": args.delta,
        "beta": args.beta,
    }
    kwargs = {k: v for k, v in overrides.items() if v is not None}
    p = replace(base, **kwargs)
    if not is_prime(p.q):
        ap.error("q は素数")
    if min(p.n, p.r, p.kappa, p.tau, p.delta) < 1 or p.r < 2 or p.delta < 2 or p.ell < 0:
        ap.error("r ≥ 2, δ ≥ 2, n・κ・τ ≥ 1, ℓ ≥ 0 が必要")
    if p.n != 1:
        ap.error("exact TV 監査は n=1 のみ対応")
    sigmas = None
    if args.sigmas is not None:
        sigmas = [float(x) for x in args.sigmas.split(",") if x.strip()]
    modes = tuple(x.strip() for x in args.modes.split(",") if x.strip())
    result = run_audit(
        p, a_seed=args.a_seed, sigmas=sigmas, modes=modes,
        message_seed=args.message_seed, sessions=args.sessions,
        recovery_seed=args.recovery_seed,
        include_recovery=not args.no_recovery,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.out is not None:
        write_new_json(args.out, result)
        print(f"saved: {args.out}")


if __name__ == "__main__":
    main()
