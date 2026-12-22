"""MNO26 §1.2 の mask/rejection-sampling sketch を toy で監査する候補モデル。

公開 chapter の §1.2 は、一様 h から

    y_l     <- G^{-1}_rand(h)
    y_{j-1} <- G^{-1}_rand((I ⊗ A) y_j)
    w       := (I_κ ⊗ A) y_0

を作り、短い challenge c に対して z_j := y_j + c s_j を返し、[BTT22] の
generalized rejection sampling を使って witness を隠す、とだけ説明する。
full version の challenge 空間・rejection 条件・opening proof との結合は未公開。

このモジュールは次の toy 候補モデルだけを扱う:
- challenge はスカラー bit c ∈ {0,1}。
- 応答 z_j は明示的に送る（CMNW24 opening proof による簡潔化は未実装）。
- rejection sampling は「全層の max |z_j| ≤ B なら受理」という単純な
  abort 条件だけを比較用に実装する。厳密な [BTT22] 方式ではない。
- 密度は block layout n=1 の条件付き離散 Gaussian 重みから計算する。
  sampler の lift 打ち切り（±12σ 程度）に依存する数値監査であり、
  統計的距離の解析的証明ではない。

乱数は再現用の random.Random で、暗号用ではない。
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import platform
import random
import sys
import time
from dataclasses import replace
from pathlib import Path

from .binding import random_setup, write_new_json
from .kron import apply_I_kron_M, gadget
from .params import Params
from .randomized_commitment import BlockGaussianSampler
from .scheme import commit

MAX_EXACT_BLOCK_STATES = 1_000_000


def _IA(p: Params, A, v: list[int]) -> list[int]:
    return apply_I_kron_M(A, v, p.q)


def _norm(v: list[int]) -> int:
    return max((abs(x) for x in v), default=0)


def _check_sigma(sigma: float) -> float:
    if not isinstance(sigma, (int, float)) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("sigma は有限の正数")
    return float(sigma)


def _check_bit_challenge(c: int) -> int:
    if type(c) is not int or c not in (0, 1):
        raise ValueError("toy の challenge は整数 0 または 1")
    return c


def _check_param_scope(p: Params, *, density: bool = False) -> None:
    if density:
        if p.n != 1:
            raise ValueError("密度監査は n=1 のみ対応")
        if p.gadget_layout != "block":
            raise ValueError("密度監査は block layout のみ対応")


def sample_mask_chain(p: Params, A, sigma: float, rng: random.Random,
                      sampler: BlockGaussianSampler | None = None) -> dict:
    """§1.2 式(2)の mask chain (h, y, w) をサンプルする。"""
    sigma = _check_sigma(sigma)
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    h = [rng.randrange(p.q) for _ in range(p.L)]
    y: list[list[int]] = [None] * (p.ell + 1)  # type: ignore[list-item]
    y[p.ell] = sampler.g_inv_rand(h, rng)
    for j in range(p.ell - 1, -1, -1):
        u = _IA(p, A, y[j + 1])
        y[j] = sampler.g_inv_rand(u, rng)
    w = _IA(p, A, y[0])
    return {"h": h, "y": y, "w": w}


def masked_openings(p: Params, A, s: list[list[int]], c: int,
                    y: list[list[int]]) -> list[list[int]]:
    """z_j := y_j + c s_j（整数のまま。mod q に落とさない）。"""
    c = _check_bit_challenge(c)
    if len(s) != p.ell + 1 or len(y) != p.ell + 1:
        raise ValueError("層数が ℓ+1 と一致しない")
    out: list[list[int]] = []
    for j in range(p.ell + 1):
        if len(s[j]) != p.s_len(j) or len(y[j]) != p.s_len(j):
            raise ValueError(f"s_{j} または y_{j} の長さが定義と一致しない")
        out.append([yy + c * ss for yy, ss in zip(y[j], s[j])])
    return out


def verify_masked_opening(p: Params, A, t: list[int], w: list[int], c: int,
                          z: list[list[int]], *, max_norm: int | None = None) -> tuple[bool, str]:
    """w + c t に対する masked opening z_j の toy 検証。

    確認する関係:
      (I_κ ⊗ A) z_0 = w + c t (mod q)
      G z_j = (I_{r^{j+1}κ} ⊗ A) z_{j+1} (mod q)  for 0 ≤ j < ℓ
    および任意で全層の max |z_j| ≤ max_norm。
    """
    c = _check_bit_challenge(c)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    if not isinstance(z, (list, tuple)) or len(z) != p.ell + 1:
        return False, "layer count"
    if len(t) != p.dims()["t"] or len(w) != p.dims()["t"]:
        return False, "t or w length"
    for j, layer in enumerate(z):
        if not isinstance(layer, (list, tuple)) or len(layer) != p.s_len(j):
            return False, f"z_{j} length"
        if any(type(x) is not int for x in layer):
            return False, f"z_{j} not integer"
    if any(type(x) is not int for x in list(t) + list(w)):
        return False, "t or w not integer"
    lhs_bottom = _IA(p, A, z[0])
    rhs_bottom = [(w[i] + c * t[i]) % p.q for i in range(len(w))]
    if lhs_bottom != rhs_bottom:
        return False, "(I⊗A)z_0 ≠ w + c t"
    for j in range(p.ell):
        if gadget(z[j], p.n, p.alpha, p.delta, p.q, p.gadget_layout) != _IA(p, A, z[j + 1]):
            return False, f"G z_{j} ≠ (I⊗A)z_{j+1}"
    if max_norm is not None and any(_norm(layer) > max_norm for layer in z):
        return False, f"norm z_j > {max_norm}"
    return True, "accepted"


def _w_from_z(p: Params, A, t: list[int], c: int, z: list[list[int]]) -> list[int]:
    bottom = _IA(p, A, z[0])
    return [(bottom[i] - c * t[i]) % p.q for i in range(len(bottom))]


def honest_masked_transcript(p: Params, A, t: list[int], s: list[list[int]],
                             sigma: float, c: int, rng: random.Random, *,
                             max_norm: int | None = None,
                             max_attempts: int = 100000,
                             sampler: BlockGaussianSampler | None = None) -> dict:
    """正直 prover の toy masked transcript (w, c, z) を返す。"""
    c = _check_bit_challenge(c)
    sigma = _check_sigma(sigma)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    for attempt in range(1, max_attempts + 1):
        chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
        z = masked_openings(p, A, s, c, chain["y"])
        if max_norm is not None and any(_norm(layer) > max_norm for layer in z):
            continue
        ok, reason = verify_masked_opening(p, A, t, chain["w"], c, z)
        if not ok:
            raise RuntimeError(f"masked opening の関係検査に失敗: {reason}")
        return {"w": chain["w"], "c": c, "z": z, "attempts": attempt}
    raise RuntimeError("max_attempts 内に受理される masked transcript が得られなかった")


def simulate_masked_transcript(p: Params, A, t: list[int], sigma: float, c: int,
                               rng: random.Random, *, max_norm: int | None = None,
                               max_attempts: int = 100000,
                               sampler: BlockGaussianSampler | None = None) -> dict:
    """witness を使わない simulator: 新しい mask chain z から w=(I⊗A)z_0-c t を作る。"""
    c = _check_bit_challenge(c)
    sigma = _check_sigma(sigma)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    for attempt in range(1, max_attempts + 1):
        chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
        z = chain["y"]
        if max_norm is not None and any(_norm(layer) > max_norm for layer in z):
            continue
        w = _w_from_z(p, A, t, c, z)
        ok, reason = verify_masked_opening(p, A, t, w, c, z)
        if not ok:
            raise RuntimeError(f"simulator transcript の関係検査に失敗: {reason}")
        return {"w": w, "c": c, "z": z, "attempts": attempt}
    raise RuntimeError("max_attempts 内に受理される simulator transcript が得られなかった")


def mask_chain_log_density(p: Params, sampler: BlockGaussianSampler,
                           chain: list[list[int]]) -> float:
    """一様 h から作る mask chain の対数密度（block layout, n=1）。

    h が一様なので、各層のブロック制約 u ごとの条件付き重みの分母 Z_u と
    ρ_σ(x)=exp(-π(x/σ)^2) の積で表せる。lift の打ち切りは sampler に合わせる。
    """
    _check_param_scope(p, density=True)
    if len(chain) != p.ell + 1:
        raise ValueError("層数が ℓ+1 と一致しない")
    q, alpha, delta = p.q, p.alpha, p.delta
    pw = [pow(delta, a, q) for a in range(alpha)]
    sigma = sampler.sigma
    logp = -p.L * math.log(q)
    for j in range(p.ell + 1):
        layer = chain[j]
        if len(layer) != p.s_len(j):
            raise ValueError(f"layer {j} の長さが定義と一致しない")
        n_blocks = len(layer) // alpha
        for b in range(n_blocks):
            block = layer[b * alpha:(b + 1) * alpha]
            u = sum(pw[a] * (block[a] % q) for a in range(alpha)) % q
            logp -= math.log(sampler.totals[u])
            for x in block:
                logp -= math.pi * (x / sigma) ** 2
    return logp


def _shift_chain(p: Params, s: list[list[int]], c: int,
                 z: list[list[int]]) -> list[list[int]]:
    return [[zz - c * ss for zz, ss in zip(z[j], s[j])] for j in range(p.ell + 1)]


def _best_honest_threshold(honest_scores: list[float],
                           target_scores: list[float]) -> tuple[float, float]:
    pairs = sorted(
        [(x, 1) for x in honest_scores] + [(x, 0) for x in target_scores],
        key=lambda t: -t[0],
    )
    n1, n0 = len(honest_scores), len(target_scores)
    tp = fp = 0
    best_diff = -2.0
    best_tau = 0.0
    i = 0
    while i < len(pairs):
        j = i
        while j < len(pairs) and pairs[j][0] == pairs[i][0]:
            if pairs[j][1]:
                tp += 1
            else:
                fp += 1
            j += 1
        diff = tp / n1 - fp / n0
        if diff > best_diff:
            best_diff = diff
            if j < len(pairs):
                best_tau = 0.5 * (pairs[j - 1][0] + pairs[j][0])
            else:
                best_tau = pairs[-1][0] - 1.0
        i = j
    return best_tau, best_diff


def transcript_tv_audit(p: Params, A, f: list[int], sigma: float, *,
                        c: int = 1, max_norm: int | None = None,
                        samples_train: int = 200, samples_test: int = 300,
                        seed: int = 0, max_attempts: int = 200000) -> dict:
    """honest と simulator の masked transcript 分布の TV を Monte Carlo 推定する。

    密度の対数比 L(z)=log P_target(z-cs) - log P_target(z) を score とし、
    train で threshold を選び、test の TPR-FPR を TV の推定値にする。
    simulator は witness を知らずに z を mask chain から作り w=(I⊗A)z_0-c t とする。
    box 条件付きの分布比較では正規化定数が異なるため threshold を学習する。
    これは数値推定であり、厳密な TV や証明ではない。
    """
    _check_param_scope(p, density=True)
    c = _check_bit_challenge(c)
    sigma = _check_sigma(sigma)
    if samples_train < 1 or samples_test < 1:
        raise ValueError("samples_train と samples_test は 1 以上")
    t, s = commit(p, A, f)
    sampler = BlockGaussianSampler(p, sigma)
    n_total = samples_train + samples_test

    def score_of(z) -> float:
        y = _shift_chain(p, s, c, z)
        return (mask_chain_log_density(p, sampler, y)
                - mask_chain_log_density(p, sampler, z))

    def draw_honest(rng: random.Random) -> tuple[list[float], int]:
        scores = []
        attempts = 0
        while len(scores) < n_total:
            chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
            z = masked_openings(p, A, s, c, chain["y"])
            attempts += 1
            if attempts > max_attempts:
                raise RuntimeError("honest の max_attempts を超過")
            if max_norm is not None and any(_norm(layer) > max_norm for layer in z):
                continue
            scores.append(score_of(z))
        return scores, attempts

    def draw_target(rng: random.Random) -> tuple[list[float], int]:
        scores = []
        attempts = 0
        while len(scores) < n_total:
            chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
            z = chain["y"]
            attempts += 1
            if attempts > max_attempts:
                raise RuntimeError("simulator の max_attempts を超過")
            if max_norm is not None and any(_norm(layer) > max_norm for layer in z):
                continue
            scores.append(score_of(z))
        return scores, attempts

    rng_h = random.Random(seed * 2 + 1)
    rng_t = random.Random(seed * 2 + 2)
    scores_h_all, attempts_h = draw_honest(rng_h)
    scores_t_all, attempts_t = draw_target(rng_t)
    h_train = scores_h_all[:samples_train]
    h_test = scores_h_all[samples_train:]
    t_train = scores_t_all[:samples_train]
    t_test = scores_t_all[samples_train:]
    tau, train_j = _best_honest_threshold(h_train, t_train)
    tpr = sum(x > tau for x in h_test) / len(h_test)
    fpr = sum(x > tau for x in t_test) / len(t_test)
    tv_hat = tpr - fpr
    se = math.sqrt(tpr * (1.0 - tpr) / len(h_test)
                   + fpr * (1.0 - fpr) / len(t_test))
    return {
        "sigma": sigma,
        "c": c,
        "max_norm": max_norm,
        "seed": seed,
        "samples_train": samples_train,
        "samples_test": samples_test,
        "threshold": tau,
        "train_youden_j": train_j,
        "test_tpr": tpr,
        "test_fpr": fpr,
        "tv_estimate": tv_hat,
        "tv_estimate_clamped": max(0.0, tv_hat),
        "standard_error_approx": se,
        "honest_attempts": attempts_h,
        "target_attempts": attempts_t,
        "honest_acceptance_rate": n_total / attempts_h,
        "target_acceptance_rate": n_total / attempts_t,
        "scope": "Monte Carlo 推定。厳密 TV ではない。",
    }


def exact_top_block_shift_tv(p: Params, A, f: list[int], sigma: float, *,
                             block_index: int = 0, bound_factor: float = 4.0) -> dict:
    """最上位層 1 ブロックの exact TV（box 条件付き）。

    s_ℓ の指定ブロック vec について、一様 h から条件付きでサンプルされる
    y ブロック分布 P_target と、c=1 の z=y+vec 分布 P_shift を、
    z の各座標が [-B,B] に入る範囲で全列挙して TV を計算する。
    B = ceil(bound_factor * sigma)。box 外の probability mass も返す。
    """
    _check_param_scope(p, density=True)
    sigma = _check_sigma(sigma)
    if type(block_index) is not int or block_index < 0:
        raise ValueError("block_index は 0 以上")
    if not isinstance(bound_factor, (int, float)) or not math.isfinite(bound_factor) or bound_factor <= 0:
        raise ValueError("bound_factor は有限の正数")
    t, s = commit(p, A, f)
    q, alpha, delta = p.q, p.alpha, p.delta
    top = s[p.ell]
    n_blocks = len(top) // alpha
    if block_index >= n_blocks:
        raise ValueError(f"block_index は 0..{n_blocks - 1}")
    vec = tuple(top[block_index * alpha:(block_index + 1) * alpha])
    sigma = _check_sigma(sigma)
    B = max(1, int(math.ceil(bound_factor * sigma)))
    states = (2 * B + 1) ** alpha
    if states > MAX_EXACT_BLOCK_STATES:
        raise ValueError(
            f"列挙状態数 (2B+1)^α = {states} が上限 {MAX_EXACT_BLOCK_STATES} を超える"
        )
    sampler = BlockGaussianSampler(p, sigma)
    pw = [pow(delta, a, q) for a in range(alpha)]
    target = []
    shifted = []
    for z in itertools.product(range(-B, B + 1), repeat=alpha):
        u = sum(pw[a] * (z[a] % q) for a in range(alpha)) % q
        wt = math.exp(-math.pi * sum((v / sigma) ** 2 for v in z)) / sampler.totals[u]
        target.append(wt)
        y = tuple(z[a] - vec[a] for a in range(alpha))
        uy = sum(pw[a] * (y[a] % q) for a in range(alpha)) % q
        wy = math.exp(-math.pi * sum((v / sigma) ** 2 for v in y)) / sampler.totals[uy]
        shifted.append(wy)
    sum_t = sum(target)
    sum_s = sum(shifted)
    if sum_t <= 0.0 or sum_s <= 0.0:
        raise ValueError("box 内の重みが 0")
    tv = 0.5 * sum(abs(a / sum_t - b / sum_s) for a, b in zip(target, shifted))
    return {
        "sigma": sigma,
        "block_index": block_index,
        "vector": list(vec),
        "bound": B,
        "bound_factor": float(bound_factor),
        "states_enumerated": states,
        "alpha": alpha,
        "target_box_mass": sum_t / q,
        "shifted_box_mass": sum_s / q,
        "tv_box_conditioned": tv,
        "scope": "最上位層 1 ブロックの box 条件付き exact TV。全 transcript の TV ではない。",
    }


def masked_transcript_checks(p: Params, A, f: list[int], sigma: float, *,
                             max_norm: int | None = None, seed: int = 0,
                             max_attempts: int = 100000) -> dict:
    """c=0,1 の honest/simulator transcript の関係式と受理を確認する。"""
    t, s = commit(p, A, f)
    checks = {}
    for c in (0, 1):
        rng_h = random.Random(seed * 10 + c * 2 + 1)
        tr_h = honest_masked_transcript(
            p, A, t, s, sigma, c, rng_h, max_norm=max_norm,
            max_attempts=max_attempts,
        )
        rng_s = random.Random(seed * 10 + c * 2 + 2)
        tr_s = simulate_masked_transcript(
            p, A, t, sigma, c, rng_s, max_norm=max_norm,
            max_attempts=max_attempts,
        )
        ok_h, reason_h = verify_masked_opening(
            p, A, t, tr_h["w"], c, tr_h["z"], max_norm=max_norm)
        ok_s, reason_s = verify_masked_opening(
            p, A, t, tr_s["w"], c, tr_s["z"], max_norm=max_norm)
        checks[str(c)] = {
            "honest_accepted": ok_h,
            "honest_reason": reason_h,
            "simulator_accepted": ok_s,
            "simulator_reason": reason_s,
            "honest_attempts": tr_h["attempts"],
            "simulator_attempts": tr_s["attempts"],
        }
    return checks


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
    }


def run_audit(p: Params, *, a_seed: int = 0, message_seed: int = 0,
              sigmas: list[float] | None = None,
              c_values: tuple[int, ...] = (0, 1),
              norm_factors: tuple[float, ...] = (),
              samples_train: int = 200, samples_test: int = 300,
              seed: int = 0, block_index: int = 0,
              exact_bound_factor: float = 4.0,
              include_full_chain: bool = True) -> dict:
    """mask chain の関係確認・最上位ブロック exact TV・MC TV audit をまとめる。"""
    _check_param_scope(p, density=True)
    for c in c_values:
        _check_bit_challenge(c)
    started = time.perf_counter()
    A = random_setup(p, a_seed).A_list()
    mrng = random.Random(message_seed)
    f = [mrng.randrange(p.q) for _ in range(p.L)]
    if sigmas is None:
        sigmas = [max(1.0, p.delta), float(p.delta) * 1.5, float(p.delta) * 2.0]
    rows = []
    for sigma in sigmas:
        sigma = _check_sigma(sigma)
        row: dict = {
            "sigma": sigma,
            "transcript_checks": masked_transcript_checks(
                p, A, f, sigma, seed=seed),
            "exact_top_block_tv": exact_top_block_shift_tv(
                p, A, f, sigma, block_index=block_index,
                bound_factor=exact_bound_factor,
            ),
        }
        if include_full_chain:
            audits = []
            for c in c_values:
                audits.append(transcript_tv_audit(
                    p, A, f, sigma, c=c, max_norm=None,
                    samples_train=samples_train, samples_test=samples_test,
                    seed=seed,
                ))
                for factor in norm_factors:
                    if not isinstance(factor, (int, float)) or factor <= 0:
                        raise ValueError("norm_factors は正の数")
                    bound = max(1, int(math.ceil(float(factor) * sigma)))
                    audits.append(transcript_tv_audit(
                        p, A, f, sigma, c=c, max_norm=bound,
                        samples_train=samples_train, samples_test=samples_test,
                        seed=seed,
                    ))
            row["full_chain_tv_audits"] = audits
        rows.append(row)
    return {
        "status": "toy_mno26_zk_mask_audit",
        "params": _params_dict(p),
        "setup": {"kind": "random_setup", "seed": a_seed, "A": A},
        "message": {"f": f, "seed": message_seed},
        "model": {
            "challenge": "scalar bit c in {0,1} (toy assumption; chapter does not fix challenge space)",
            "response": "explicit z_j; CMNW24 compressed opening proof not implemented",
            "rejection_sampling": "only simple norm-bound abort candidate; exact [BTT22] not implemented",
            "density": "block layout n=1; conditional Gaussian weights with sampler lift truncation",
        },
        "rows": rows,
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "elapsed_seconds": round(time.perf_counter() - started, 6),
        },
        "scope": (
            "MNO26 §1.2 §Zero-Knowledge paragraph の toy 候補モデル監査。"
            "full version の challenge 空間・[BTT22] generalized rejection sampling・"
            "compressed opening proof との結合・論文パラメータは未実装/未検証。"
        ),
        "caveats": [
            "公開 chapter の §1.2 は main idea の sketch であり、full version の構成ではない。",
            "challenge をスカラー bit c∈{0,1} と仮定した toy モデル。",
            "z_j を明示的に送るモデルで、CMNW24 opening proof による簡潔化は実装していない。",
            "rejection sampling は単純な max-norm abort の比較のみ。厳密な [BTT22] generalized rejection sampling ではない。",
            "exact TV は最上位層 1 ブロックの box 条件付きで、全 transcript の TV ではない。",
            "full-chain TV は Monte Carlo 推定で、train/test split と標準誤差付きの数値。",
            "密度は block layout n=1、sampler の ±12σ 程度の lift 打ち切りに依存する。",
            "乱数は再現用の random.Random で暗号用ではない。",
            "論文パラメータ・安全性証明・MSIS 困難性・HVZK の証明を検証したものではない。",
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
        prog="cmnw24_recovery.mno26_zk_mask",
        description="MNO26 §1.2 mask chain の toy 監査",
    )
    ap.add_argument("--preset", choices=("toy", "toy31", "toy61"), default="toy31")
    ap.add_argument("--q", type=int, default=None)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--r", type=int, default=None)
    ap.add_argument("--kappa", type=int, default=None)
    ap.add_argument("--tau", type=int, default=None)
    ap.add_argument("--ell", type=int, default=None)
    ap.add_argument("--delta", type=int, default=None)
    ap.add_argument("--beta", type=int, default=None)
    ap.add_argument("--sigmas", default=None,
                    help="カンマ区切りの sigma 列")
    ap.add_argument("--c-values", default="0,1")
    ap.add_argument("--norm-factors", default="",
                    help="カンマ区切りの max_norm = ceil(factor*sigma) 候補")
    ap.add_argument("--samples-train", type=int, default=200)
    ap.add_argument("--samples-test", type=int, default=300)
    ap.add_argument("--a-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--block-index", type=int, default=0)
    ap.add_argument("--exact-bound-factor", type=float, default=4.0)
    ap.add_argument("--no-full-chain", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    base = preset_params(args.preset)
    overrides = {
        "q": args.q, "n": args.n, "r": args.r, "kappa": args.kappa,
        "tau": args.tau, "ell": args.ell, "delta": args.delta,
        "beta": args.beta,
    }
    p = replace(base, **{k: v for k, v in overrides.items() if v is not None})
    if p.n != 1:
        ap.error("密度監査は n=1 のみ対応")
    sigmas = None
    if args.sigmas is not None:
        sigmas = [float(x) for x in args.sigmas.split(",") if x.strip()]
    c_values = tuple(int(x.strip()) for x in args.c_values.split(",") if x.strip())
    norm_factors = tuple(float(x) for x in args.norm_factors.split(",") if x.strip())
    result = run_audit(
        p, a_seed=args.a_seed, message_seed=args.message_seed,
        sigmas=sigmas, c_values=c_values, norm_factors=norm_factors,
        samples_train=args.samples_train, samples_test=args.samples_test,
        seed=args.seed, block_index=args.block_index,
        exact_bound_factor=args.exact_bound_factor,
        include_full_chain=not args.no_full_chain,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.out is not None:
        write_new_json(args.out, result)
        print(f"saved: {args.out}")


if __name__ == "__main__":
    main()
