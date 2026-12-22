"""非 toy 基本方式で MNO26 §1.2 mask chain を sampled 監査する。

toy 版 (`mno26_zk_mask.py`) の exact density/TV は q^α が小さい場合に限る。
ここでは `CosetGaussianSampler` を既存の mask chain に差し込み、
- 関係式と受理の検査
- honest/simulator の層ごとの生の平均・最大絶対値の比較
のみを行う。exact 密度・TV は非 toy では列挙不能なので計算しない。
rejection は toy と同じ単純な max-norm abort 候補のみで、
[BTT22] generalized rejection sampling や full version の構成ではない。
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import random
import statistics
import sys
import time
from dataclasses import replace
from pathlib import Path

from .binding import write_new_json
from .coset_gaussian import CosetGaussianSampler
from .mno26_zk_mask import (
    honest_masked_transcript,
    simulate_masked_transcript,
    verify_masked_opening,
)
from .params import Params
from .scheme import commit, setup


def _check_sigma(sigma: float) -> float:
    if not isinstance(sigma, (int, float)) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("sigma は有限の正数")
    return float(sigma)


def make_sampler(p: Params, sigma: float) -> CosetGaussianSampler:
    """Params に合わせた核 coset sampler を作る。"""
    return CosetGaussianSampler(
        p.q, p.delta, p.alpha, _check_sigma(sigma),
        n=p.n, layout=p.gadget_layout)


def _layer_max_abs(layer: list[int]) -> int:
    return max((abs(x) for x in layer), default=0)


def sampled_transcript_checks(
    p: Params,
    A,
    f: list[int],
    sigma: float,
    *,
    max_norm: int | None = None,
    seed: int = 0,
    sampler: CosetGaussianSampler | None = None,
    t_s: tuple[list[int], list[list[int]]] | None = None,
) -> dict:
    """c=0,1 の honest/simulator transcript の関係式・受理・norm を確認する。"""
    t, s = commit(p, A, f) if t_s is None else t_s
    if sampler is None:
        sampler = make_sampler(p, sigma)
    checks = {}
    for c in (0, 1):
        rng_h = random.Random(seed * 10 + c * 2 + 1)
        tr_h = honest_masked_transcript(
            p, A, t, s, sigma, c, rng_h,
            max_norm=max_norm, sampler=sampler)
        rng_s = random.Random(seed * 10 + c * 2 + 2)
        tr_s = simulate_masked_transcript(
            p, A, t, sigma, c, rng_s,
            max_norm=max_norm, sampler=sampler)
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
            "honest_layer_max_abs": [
                _layer_max_abs(layer) for layer in tr_h["z"]],
            "simulator_layer_max_abs": [
                _layer_max_abs(layer) for layer in tr_s["z"]],
        }
    return checks


def _raw_transcript_stats(transcript: dict) -> tuple[list[float], list[int]]:
    z = transcript["z"]
    means = [sum(layer) / len(layer) for layer in z]
    maxs = [_layer_max_abs(layer) for layer in z]
    return means, maxs


def leak_diagnostics(
    p: Params,
    A,
    f: list[int],
    sigma: float,
    *,
    c: int = 1,
    sessions: int = 2,
    max_norm: int | None = None,
    seed: int = 0,
    sampler: CosetGaussianSampler | None = None,
    t_s: tuple[list[int], list[list[int]]] | None = None,
) -> dict:
    """honest と simulator の z の生の平均・max を比較する診断。

    TV 推定ではない。c=1 では honest の z_j = y_j + s_j に非負桁の s_j が
    加わるため、層の符号付き平均が simulator より正にずれるかを観測する。
    """
    if type(c) is not int or c not in (0, 1):
        raise ValueError("toy 候補の challenge は 0 または 1")
    if not isinstance(sessions, int) or sessions < 1:
        raise ValueError("sessions は 1 以上")
    t, s = commit(p, A, f) if t_s is None else t_s
    if sampler is None:
        sampler = make_sampler(p, sigma)
    out: dict = {"c": c, "sessions": sessions, "max_norm": max_norm}
    for kind in ("honest", "simulator"):
        layer_means: list[list[float]] = [[] for _ in range(p.ell + 1)]
        layer_maxs: list[list[int]] = [[] for _ in range(p.ell + 1)]
        attempts: list[int] = []
        for i in range(sessions):
            rng = random.Random(seed * 100 + c * 20 + (0 if kind == "honest" else 10) + i)
            if kind == "honest":
                tr = honest_masked_transcript(
                    p, A, t, s, sigma, c, rng,
                    max_norm=max_norm, sampler=sampler)
            else:
                tr = simulate_masked_transcript(
                    p, A, t, sigma, c, rng,
                    max_norm=max_norm, sampler=sampler)
            means, maxs = _raw_transcript_stats(tr)
            for j in range(p.ell + 1):
                layer_means[j].append(means[j])
                layer_maxs[j].append(maxs[j])
            attempts.append(tr["attempts"])
        out[f"{kind}_layer_signed_mean"] = [
            statistics.mean(v) for v in layer_means]
        out[f"{kind}_layer_signed_std"] = [
            statistics.pstdev(v) if len(v) > 1 else 0.0 for v in layer_means]
        out[f"{kind}_layer_max_abs_mean"] = [
            statistics.mean(v) for v in layer_maxs]
        out[f"{kind}_layer_max_abs_max"] = [max(v) for v in layer_maxs]
        out[f"{kind}_attempts"] = attempts
        out[f"{kind}_mean_attempts"] = statistics.mean(attempts)
    out["scope"] = (
        "生の z の層平均・最大絶対値の比較であり、TV や分布距離の推定ではない。"
    )
    return out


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
        "gadget_layout": p.gadget_layout,
    }


def run_sampled_audit(
    p: Params,
    *,
    a_seed: int = 0,
    message_seed: int = 0,
    sigma_factors: tuple[float, ...] = (1.0,),
    sessions: int = 2,
    max_norm_factor: float | None = None,
    include_leak: bool = True,
    leak_c_values: tuple[int, ...] = (0, 1),
    seed: int = 0,
) -> dict:
    """非 toy 基本方式の sampled mask 監査を実行する。"""
    if not sigma_factors:
        raise ValueError("sigma_factors は空にできない")
    if not isinstance(sessions, int) or sessions < 1:
        raise ValueError("sessions は 1 以上")
    for c in leak_c_values:
        if type(c) is not int or c not in (0, 1):
            raise ValueError("leak_c_values は 0 または 1")
    if max_norm_factor is not None:
        if (not isinstance(max_norm_factor, (int, float))
                or not math.isfinite(max_norm_factor)
                or max_norm_factor <= 0):
            raise ValueError("max_norm_factor は正の有限値")

    started = time.perf_counter()
    A = setup(p, random.Random(a_seed))
    mrng = random.Random(message_seed)
    f = [mrng.randrange(p.q) for _ in range(p.L)]
    t, s = commit(p, A, f)

    rows = []
    for factor in sigma_factors:
        if (not isinstance(factor, (int, float))
                or not math.isfinite(factor) or factor <= 0):
            raise ValueError("sigma_factors は正の有限値")
        sigma = _check_sigma(float(factor) * float(p.delta))
        max_norm = None
        if max_norm_factor is not None:
            max_norm = max(1, int(math.ceil(float(max_norm_factor) * sigma)))
        sampler = make_sampler(p, sigma)
        row: dict = {
            "sigma_factor": float(factor),
            "sigma": sigma,
            "max_norm": max_norm,
            "transcript_checks": sampled_transcript_checks(
                p, A, f, sigma, max_norm=max_norm, seed=seed,
                sampler=sampler, t_s=(t, s)),
        }
        if include_leak:
            row["leak_diagnostics"] = [
                leak_diagnostics(
                    p, A, f, sigma, c=c, sessions=sessions,
                    max_norm=max_norm, seed=seed, sampler=sampler, t_s=(t, s))
                for c in leak_c_values
            ]
        stats = sampler.stats
        calls = stats["enumeration_calls"]
        stats["average_points_per_block"] = (
            stats["enumeration_points_total"] / calls if calls else 0.0)
        row["sampler_stats"] = stats
        rows.append(row)

    all_ok = True
    for row in rows:
        for c in (0, 1):
            ck = row["transcript_checks"][str(c)]
            all_ok = all_ok and ck["honest_accepted"] and ck["simulator_accepted"]
    return {
        "status": "sampled_mno26_zk_mask_field_audit",
        "params": _params_dict(p),
        "setup": {"kind": "setup", "seed": a_seed, "A": A},
        "message": {"f": f, "seed": message_seed},
        "model": {
            "challenge": "scalar bit c in {0,1} (toy assumption; chapter does not fix challenge space)",
            "response": "explicit z_j; CMNW24 compressed opening proof not implemented",
            "rejection_sampling": "only simple max-norm abort candidate; exact [BTT22] not implemented",
            "sampling": "exact coset enumeration with Gaussian weight and radius cutoff max(3.5σ, nearest+3.5σ)",
            "density_tv": "not computed; exact enumeration/TV infeasible at non-toy q",
        },
        "rows": rows,
        "all_relation_checks_accepted": all_ok,
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "elapsed_seconds": round(time.perf_counter() - started, 6),
        },
        "scope": (
            "非 toy 基本方式 (cmnw24_recovery) に対する MNO26 §1.2 候補モデルの "
            "sampled 監査。exact TV・[BTT22] rejection・full version は対象外。"
        ),
        "caveats": [
            "公開 chapter の §1.2 は main idea の sketch であり full version ではない。",
            "challenge はスカラー bit c∈{0,1} と仮定した候補モデル。",
            "z_j を明示的に送るモデルで、CMNW24 opening proof による簡潔化は未実装。",
            "rejection は単純な max-norm abort 候補のみで、[BTT22] generalized rejection sampling ではない。",
            "離散 Gaussian sampler は半径 max(3.5σ, nearest+3.5σ) の列挙打ち切りを使う厳密候補であり、exact 密度・TV を計算していない。",
            "leak_diagnostics は生の z の平均・最大絶対値の比較で、TV 推定ではない。",
            "乱数は再現用の random.Random で暗号用ではない。",
            "論文パラメータ・安全性証明・MSIS 困難性・HVZK の証明を検証したものではない。",
        ],
    }


def preset_params(name: str) -> Params:
    from .experiments import presets
    table = presets()
    if name not in table:
        raise ValueError(f"未知の preset: {name}")
    return table[name]


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_zk_mask_sampled",
        description="非 toy 基本方式の MNO26 §1.2 mask chain sampled 監査",
    )
    ap.add_argument("--preset", default="L9-r8-a3")
    ap.add_argument("--q", type=int, default=None)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--r", type=int, default=None)
    ap.add_argument("--kappa", type=int, default=None)
    ap.add_argument("--tau", type=int, default=None)
    ap.add_argument("--ell", type=int, default=None)
    ap.add_argument("--delta", type=int, default=None)
    ap.add_argument("--beta", type=int, default=None)
    ap.add_argument("--sigma-factors", default="1.0")
    ap.add_argument("--sessions", type=int, default=2)
    ap.add_argument("--max-norm-factor", type=float, default=None)
    ap.add_argument("--leak-c-values", default="0,1")
    ap.add_argument("--no-leak", action="store_true")
    ap.add_argument("--a-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    base = preset_params(args.preset)
    overrides = {
        "q": args.q, "n": args.n, "r": args.r, "kappa": args.kappa,
        "tau": args.tau, "ell": args.ell, "delta": args.delta,
        "beta": args.beta,
    }
    p = replace(base, **{k: v for k, v in overrides.items() if v is not None})
    sigma_factors = tuple(
        float(x) for x in args.sigma_factors.split(",") if x.strip())
    leak_c_values = tuple(
        int(x.strip()) for x in args.leak_c_values.split(",") if x.strip())
    result = run_sampled_audit(
        p, a_seed=args.a_seed, message_seed=args.message_seed,
        sigma_factors=sigma_factors, sessions=args.sessions,
        max_norm_factor=args.max_norm_factor,
        include_leak=not args.no_leak,
        leak_c_values=leak_c_values, seed=args.seed,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.out is not None:
        write_new_json(args.out, result)
        print(f"saved: {args.out}")


if __name__ == "__main__":
    main()
