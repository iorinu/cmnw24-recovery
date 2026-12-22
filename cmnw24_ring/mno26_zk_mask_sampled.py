"""環方式で MNO26 §1.2 型の mask chain を sampled 監査する候補モデル。

環方式のコミットメントは基本方式と形が異なる:
    s2 = G^{-1}(f), s1 = G^{-1}((I ⊗ A2) s2), t = (I ⊗ A1) s1
および s1, s2 は R_q = Z_q[X]/(X^d+1) の元のベクトルである。
そのため MNO26 §1.2 の式をそのまま適用するのではなく、次の2層の候補を置く:
    y2 <- G^{-1}_rand(h)             (h は R_q^{capacity} の一様元)
    y1 <- G^{-1}_rand((I⊗A2) y2)
    w  := (I⊗A1) y1
    z1 = y1 + c s1, z2 = y2 + c s2
検証は (I⊗A1) z1 = w + c t と G z1 = (I⊗A2) z2 (mod q) を確認する。

これは MNO26 §1.2 の直接の同型ではなく、環方式向けの候補モデルである。
challenge はスカラー bit、z は明示送信、rejection は単純な max-norm abort 候補
だけを扱う。full version、[BTT22] generalized rejection sampling、exact TV は
対象外。乱数は再現用の random.Random で暗号用ではない。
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
from pathlib import Path

from cmnw24_recovery.binding import write_new_json
from cmnw24_recovery.coset_gaussian import CosetGaussianSampler

from .params import RingParams, all_presets, preset_provenance
from .scheme import gadget_apply, make_instance, mat_blocks
from .ring import Ring


def _check_sigma(sigma: float) -> float:
    if not isinstance(sigma, (int, float)) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError("sigma は有限の正数")
    return float(sigma)


def _check_c(c: int) -> int:
    if type(c) is not int or c not in (0, 1):
        raise ValueError("toy 候補の challenge は整数 0 または 1")
    return c


def _check_ring_vec(p: RingParams, vec, length: int, *, name: str,
                    allow_noncanonical: bool = True) -> None:
    if not isinstance(vec, (list, tuple)) or len(vec) != length:
        raise ValueError(f"{name} の長さが {length} と一致しない")
    q, d = p.q, p.d
    for elem in vec:
        if not isinstance(elem, (list, tuple)) or len(elem) != d:
            raise ValueError(f"{name} の環元の長さが d={d} と一致しない")
        for x in elem:
            if type(x) is not int:
                raise ValueError(f"{name} に整数でない成分がある")
            if not allow_noncanonical and not (0 <= x < q):
                raise ValueError(f"{name} の成分が 0 ≤ x < q でない")


def _encode_rows(p: RingParams, A) -> list:
    R = Ring(p.q, p.d)
    return [[R.enc(a) for a in row] for row in A]


def _ring_mod(p: RingParams, vec) -> list[list[int]]:
    q = p.q
    return [[x % q for x in elem] for elem in vec]


def make_ring_sampler(p: RingParams, sigma: float) -> CosetGaussianSampler:
    """環方式の R_q 各係数に使う gadget coset sampler を作る。"""
    return CosetGaussianSampler(
        p.q, p.delta, p.alpha, _check_sigma(sigma), n=1, layout="block")


def ring_g_inv_rand(p: RingParams, vec, sampler: CosetGaussianSampler,
                    rng: random.Random) -> list[list[int]]:
    """R_q ベクトル vec に対する G^{-1}_rand。各係数を独立に α 桁へ分解する。"""
    _check_ring_vec(p, vec, len(vec), name="u", allow_noncanonical=True)
    q, d, alpha = p.q, p.d, p.alpha
    out: list[list[int]] = []
    for elem in vec:
        digs = [[0] * d for _ in range(alpha)]
        for c in range(d):
            ys = sampler.sample_block(elem[c] % q, rng)
            for k in range(alpha):
                digs[k][c] = ys[k]
        out.extend(digs)
    return out


def sample_ring_mask_chain(
    p: RingParams,
    A1,
    A2,
    sigma: float,
    rng: random.Random,
    *,
    sampler: CosetGaussianSampler | None = None,
    eA1=None,
    eA2=None,
) -> dict:
    """環方式向け2層 mask chain (h, y1, y2, w) をサンプルする。"""
    if sampler is None:
        sampler = make_ring_sampler(p, sigma)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    q, d, capacity = p.q, p.d, p.capacity
    h = [[rng.randrange(q) for _ in range(d)] for _ in range(capacity)]
    y2 = ring_g_inv_rand(p, h, sampler, rng)
    inner = mat_blocks(p, eA2, _ring_mod(p, y2), p.r0 * p.r1)
    y1 = ring_g_inv_rand(p, inner, sampler, rng)
    w = mat_blocks(p, eA1, _ring_mod(p, y1), p.r0)
    return {"h": h, "y1": y1, "y2": y2, "w": w}


def masked_ring_openings(
    p: RingParams,
    s1,
    s2,
    c: int,
    y1,
    y2,
) -> tuple[list[list[int]], list[list[int]]]:
    """z1 := y1 + c s1, z2 := y2 + c s2（整数のまま、mod q に落とさない）。"""
    c = _check_c(c)
    dims = p.dims()
    _check_ring_vec(p, s1, dims["s1"], name="s1")
    _check_ring_vec(p, s2, dims["s2"], name="s2")
    _check_ring_vec(p, y1, dims["s1"], name="y1")
    _check_ring_vec(p, y2, dims["s2"], name="y2")
    z1 = [[yy + c * ss for yy, ss in zip(ya, sa)] for ya, sa in zip(y1, s1)]
    z2 = [[yy + c * ss for yy, ss in zip(ya, sa)] for ya, sa in zip(y2, s2)]
    return z1, z2


def _raw_norm_vec(vec) -> int:
    return max((abs(x) for elem in vec for x in elem), default=0)


def verify_masked_ring_opening(
    p: RingParams,
    A1,
    A2,
    t,
    w,
    c: int,
    z1,
    z2,
    *,
    max_norm: int | None = None,
    eA1=None,
    eA2=None,
) -> tuple[bool, str]:
    """w + c t に対する環方式 mask opening の関係式を検査する。

    確認する関係:
      (I_{r0} ⊗ A1) z1 = w + c t (mod q)
      G z1 = (I_{r0 r1} ⊗ A2) z2 (mod q)
    および任意で z1, z2 の全係数の max |x| ≤ max_norm。
    """
    c = _check_c(c)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    dims = p.dims()
    for name, vec, length in (
        ("t", t, dims["t"]),
        ("w", w, dims["t"]),
        ("z1", z1, dims["s1"]),
        ("z2", z2, dims["s2"]),
    ):
        try:
            _check_ring_vec(p, vec, length, name=name)
        except ValueError as exc:
            return False, str(exc)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    q = p.q
    z1m = _ring_mod(p, z1)
    z2m = _ring_mod(p, z2)
    lhs_bottom = mat_blocks(p, eA1, z1m, p.r0)
    rhs_bottom = [
        [(w[i][j] + c * t[i][j]) % q for j in range(p.d)]
        for i in range(dims["t"])
    ]
    if lhs_bottom != rhs_bottom:
        return False, "(I⊗A1)z1 ≠ w + c t"
    if gadget_apply(p, z1m) != mat_blocks(p, eA2, z2m, p.r0 * p.r1):
        return False, "G z1 ≠ (I⊗A2)z2"
    if max_norm is not None and max(_raw_norm_vec(z1), _raw_norm_vec(z2)) > max_norm:
        return False, f"norm z > {max_norm}"
    return True, "accepted"


def _ring_w_from_z(p: RingParams, A1, t, c: int, z1, *, eA1=None) -> list[list[int]]:
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    bottom = mat_blocks(p, eA1, _ring_mod(p, z1), p.r0)
    q = p.q
    return [
        [(bottom[i][j] - c * t[i][j]) % q for j in range(p.d)]
        for i in range(len(bottom))
    ]


def honest_ring_masked_transcript(
    p: RingParams,
    A1,
    A2,
    t,
    s1,
    s2,
    sigma: float,
    c: int,
    rng: random.Random,
    *,
    max_norm: int | None = None,
    max_attempts: int = 100000,
    sampler: CosetGaussianSampler | None = None,
    eA1=None,
    eA2=None,
) -> dict:
    """正直 prover の環方式 masked transcript (w, c, z1, z2) を返す。"""
    c = _check_c(c)
    sigma = _check_sigma(sigma)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    if sampler is None:
        sampler = make_ring_sampler(p, sigma)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    for attempt in range(1, max_attempts + 1):
        chain = sample_ring_mask_chain(
            p, A1, A2, sigma, rng, sampler=sampler, eA1=eA1, eA2=eA2)
        z1, z2 = masked_ring_openings(p, s1, s2, c, chain["y1"], chain["y2"])
        if max_norm is not None and max(_raw_norm_vec(z1), _raw_norm_vec(z2)) > max_norm:
            continue
        ok, reason = verify_masked_ring_opening(
            p, A1, A2, t, chain["w"], c, z1, z2,
            max_norm=max_norm, eA1=eA1, eA2=eA2)
        if not ok:
            raise RuntimeError(f"環 masked opening の関係検査に失敗: {reason}")
        return {
            "w": chain["w"], "c": c, "z1": z1, "z2": z2,
            "attempts": attempt,
        }
    raise RuntimeError("max_attempts 内に受理される環 masked transcript が得られなかった")


def simulate_ring_masked_transcript(
    p: RingParams,
    A1,
    A2,
    t,
    sigma: float,
    c: int,
    rng: random.Random,
    *,
    max_norm: int | None = None,
    max_attempts: int = 100000,
    sampler: CosetGaussianSampler | None = None,
    eA1=None,
    eA2=None,
) -> dict:
    """witness を使わない simulator: 新しい mask chain から w=(I⊗A1)z1-c t を作る。"""
    c = _check_c(c)
    sigma = _check_sigma(sigma)
    if max_norm is not None and (type(max_norm) is not int or max_norm < 0):
        raise ValueError("max_norm は 0 以上の整数または None")
    if sampler is None:
        sampler = make_ring_sampler(p, sigma)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    for attempt in range(1, max_attempts + 1):
        chain = sample_ring_mask_chain(
            p, A1, A2, sigma, rng, sampler=sampler, eA1=eA1, eA2=eA2)
        z1, z2 = chain["y1"], chain["y2"]
        if max_norm is not None and max(_raw_norm_vec(z1), _raw_norm_vec(z2)) > max_norm:
            continue
        w = _ring_w_from_z(p, A1, t, c, z1, eA1=eA1)
        ok, reason = verify_masked_ring_opening(
            p, A1, A2, t, w, c, z1, z2,
            max_norm=max_norm, eA1=eA1, eA2=eA2)
        if not ok:
            raise RuntimeError(f"simulator の環 masked transcript 関係検査に失敗: {reason}")
        return {
            "w": w, "c": c, "z1": z1, "z2": z2,
            "attempts": attempt,
        }
    raise RuntimeError("max_attempts 内に受理される simulator 環 transcript が得られなかった")


def sampled_ring_transcript_checks(
    p: RingParams,
    A1,
    A2,
    t,
    s1,
    s2,
    sigma: float,
    *,
    max_norm: int | None = None,
    seed: int = 0,
    sampler: CosetGaussianSampler | None = None,
    eA1=None,
    eA2=None,
) -> dict:
    """c=0,1 の honest/simulator 環 transcript の関係式・受理・norm を確認する。"""
    if sampler is None:
        sampler = make_ring_sampler(p, sigma)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    checks = {}
    for c in (0, 1):
        rng_h = random.Random(seed * 10 + c * 2 + 1)
        tr_h = honest_ring_masked_transcript(
            p, A1, A2, t, s1, s2, sigma, c, rng_h,
            max_norm=max_norm, sampler=sampler, eA1=eA1, eA2=eA2)
        rng_s = random.Random(seed * 10 + c * 2 + 2)
        tr_s = simulate_ring_masked_transcript(
            p, A1, A2, t, sigma, c, rng_s,
            max_norm=max_norm, sampler=sampler, eA1=eA1, eA2=eA2)
        ok_h, reason_h = verify_masked_ring_opening(
            p, A1, A2, t, tr_h["w"], c, tr_h["z1"], tr_h["z2"],
            max_norm=max_norm, eA1=eA1, eA2=eA2)
        ok_s, reason_s = verify_masked_ring_opening(
            p, A1, A2, t, tr_s["w"], c, tr_s["z1"], tr_s["z2"],
            max_norm=max_norm, eA1=eA1, eA2=eA2)
        checks[str(c)] = {
            "honest_accepted": ok_h,
            "honest_reason": reason_h,
            "simulator_accepted": ok_s,
            "simulator_reason": reason_s,
            "honest_attempts": tr_h["attempts"],
            "simulator_attempts": tr_s["attempts"],
            "honest_layer_max_abs": {
                "z1": _raw_norm_vec(tr_h["z1"]),
                "z2": _raw_norm_vec(tr_h["z2"]),
            },
            "simulator_layer_max_abs": {
                "z1": _raw_norm_vec(tr_s["z1"]),
                "z2": _raw_norm_vec(tr_s["z2"]),
            },
        }
    return checks


def _flat_ring_vec_stats(vec) -> tuple[float, int]:
    flat = [x for elem in vec for x in elem]
    return sum(flat) / len(flat), max((abs(x) for x in flat), default=0)


def ring_leak_diagnostics(
    p: RingParams,
    A1,
    A2,
    t,
    s1,
    s2,
    sigma: float,
    *,
    c: int = 1,
    sessions: int = 2,
    max_norm: int | None = None,
    seed: int = 0,
    sampler: CosetGaussianSampler | None = None,
    eA1=None,
    eA2=None,
) -> dict:
    """honest と simulator の z1,z2 の生の平均・max を比較する診断。"""
    c = _check_c(c)
    if not isinstance(sessions, int) or sessions < 1:
        raise ValueError("sessions は 1 以上")
    if sampler is None:
        sampler = make_ring_sampler(p, sigma)
    if eA1 is None:
        eA1 = _encode_rows(p, A1)
    if eA2 is None:
        eA2 = _encode_rows(p, A2)
    labels = ["z1", "z2"]
    out: dict = {"c": c, "sessions": sessions, "max_norm": max_norm,
                 "layer_order": labels}
    for kind in ("honest", "simulator"):
        means_by_layer: list[list[float]] = [[], []]
        maxs_by_layer: list[list[int]] = [[], []]
        attempts: list[int] = []
        for i in range(sessions):
            rng = random.Random(seed * 100 + c * 20 + (0 if kind == "honest" else 10) + i)
            if kind == "honest":
                tr = honest_ring_masked_transcript(
                    p, A1, A2, t, s1, s2, sigma, c, rng,
                    max_norm=max_norm, sampler=sampler, eA1=eA1, eA2=eA2)
            else:
                tr = simulate_ring_masked_transcript(
                    p, A1, A2, t, sigma, c, rng,
                    max_norm=max_norm, sampler=sampler, eA1=eA1, eA2=eA2)
            for j, key in enumerate(("z1", "z2")):
                mean, mx = _flat_ring_vec_stats(tr[key])
                means_by_layer[j].append(mean)
                maxs_by_layer[j].append(mx)
            attempts.append(tr["attempts"])
        out[f"{kind}_layer_signed_mean"] = [
            statistics.mean(v) for v in means_by_layer]
        out[f"{kind}_layer_signed_std"] = [
            statistics.pstdev(v) if len(v) > 1 else 0.0 for v in means_by_layer]
        out[f"{kind}_layer_max_abs_mean"] = [
            statistics.mean(v) for v in maxs_by_layer]
        out[f"{kind}_layer_max_abs_max"] = [max(v) for v in maxs_by_layer]
        out[f"{kind}_attempts"] = attempts
        out[f"{kind}_mean_attempts"] = statistics.mean(attempts)
    out["scope"] = (
        "生の z1,z2 の全係数平均・最大絶対値の比較であり、TV や分布距離の推定ではない。"
    )
    return out


def run_ring_sampled_audit(
    p: RingParams,
    *,
    a_seed: int = 0,
    message_seed: int = 0,
    sigma_factors: tuple[float, ...] = (1.0,),
    sessions: int = 2,
    max_norm_factor: float | None = None,
    include_leak: bool = True,
    leak_c_values: tuple[int, ...] = (0, 1),
    seed: int = 0,
    include_instance: bool = False,
) -> dict:
    """環方式の sampled mask 監査を実行する。"""
    p.require_capacity()
    if not sigma_factors:
        raise ValueError("sigma_factors は空にできない")
    if not isinstance(sessions, int) or sessions < 1:
        raise ValueError("sessions は 1 以上")
    for c in leak_c_values:
        _check_c(c)
    if max_norm_factor is not None:
        if (not isinstance(max_norm_factor, (int, float))
                or not math.isfinite(max_norm_factor)
                or max_norm_factor <= 0):
            raise ValueError("max_norm_factor は正の有限値")

    started = time.perf_counter()
    mrng = random.Random(message_seed)
    f = [[mrng.randrange(p.q) for _ in range(p.d)] for _ in range(p.L)]
    # make_instance は f を末尾ゼロ詰めし、A1/A2/z/t/s1/s2 を決める。
    stmt, wit = make_instance(p, random.Random(a_seed), f=f)
    A1, A2, t = stmt.A1, stmt.A2, stmt.t
    s1, s2 = wit.s1, wit.s2
    eA1 = stmt.cache["enc_A1"]
    eA2 = stmt.cache["enc_A2"]

    rows = []
    for factor in sigma_factors:
        if (not isinstance(factor, (int, float))
                or not math.isfinite(factor) or factor <= 0):
            raise ValueError("sigma_factors は正の有限値")
        sigma = _check_sigma(float(factor) * float(p.delta))
        max_norm = None
        if max_norm_factor is not None:
            max_norm = max(1, int(math.ceil(float(max_norm_factor) * sigma)))
        sampler = make_ring_sampler(p, sigma)
        row: dict = {
            "sigma_factor": float(factor),
            "sigma": sigma,
            "max_norm": max_norm,
            "transcript_checks": sampled_ring_transcript_checks(
                p, A1, A2, t, s1, s2, sigma, max_norm=max_norm, seed=seed,
                sampler=sampler, eA1=eA1, eA2=eA2),
        }
        if include_leak:
            row["leak_diagnostics"] = [
                ring_leak_diagnostics(
                    p, A1, A2, t, s1, s2, sigma, c=c, sessions=sessions,
                    max_norm=max_norm, seed=seed, sampler=sampler,
                    eA1=eA1, eA2=eA2)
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
    result = {
        "status": "sampled_mno26_zk_mask_ring_audit",
        "params": p.summary(),
        "provenance": preset_provenance(p),
        "setup": {
            "kind": "make_instance",
            "a_seed": a_seed,
            "message_seed": message_seed,
            "rng": "random.Random",
        },
        "model": {
            "challenge": "scalar bit c in {0,1} (toy assumption; chapter does not fix challenge space)",
            "structure": "ring analog with two mask layers y2,y1 for s2,s1; not literally MNO26 §1.2",
            "response": "explicit z1,z2; CMNW24 compressed opening proof not implemented",
            "rejection_sampling": "only simple max-norm abort candidate; exact [BTT22] not implemented",
            "sampling": "exact scalar coset enumeration per R_q coefficient with radius cutoff max(3.5σ, nearest+3.5σ)",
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
            "環方式 (cmnw24_ring) の MNO26 §1.2 型候補モデルの sampled 監査。"
            "環方式のコミットメントに合わせた2層 mask の候補であり、"
            "MNO26 full version・exact TV・[BTT22] rejection・安全性証明は対象外。"
        ),
        "caveats": [
            "公開 chapter の §1.2 は main idea の sketch であり full version ではない。",
            "環方式は基本方式とコミットメント形が異なるため、MNO26 §1.2 の直接の同型ではない候補モデルである。",
            "challenge はスカラー bit c∈{0,1} と仮定した候補モデル。",
            "z1,z2 を明示的に送るモデルで、CMNW24 opening proof による簡潔化は未実装。",
            "rejection は単純な max-norm abort 候補のみで、[BTT22] generalized rejection sampling ではない。",
            "離散 Gaussian sampler は半径 max(3.5σ, nearest+3.5σ) の列挙打ち切りを使う厳密候補であり、exact 密度・TV を計算していない。",
            "leak_diagnostics は生の z1,z2 の平均・最大絶対値の比較で、TV 推定ではない。",
            "乱数は再現用の random.Random で暗号用ではない。",
            "論文パラメータ・安全性証明・MSIS 困難性・HVZK の証明を検証したものではない。",
        ],
    }
    if include_instance:
        result["instance"] = {
            "A1": A1, "A2": A2, "t": t, "f_padded": wit.f,
            "s1": s1, "s2": s2, "z_eval": stmt.z,
        }
    return result


def preset_params(name: str) -> RingParams:
    table = all_presets()
    if name not in table:
        raise ValueError(f"未知の preset: {name}")
    return table[name]


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_ring.mno26_zk_mask_sampled",
        description="環方式の MNO26 §1.2 型 mask chain sampled 監査",
    )
    ap.add_argument("--preset", default="mid-d32")
    ap.add_argument("--sigma-factors", default="1.0")
    ap.add_argument("--sessions", type=int, default=2)
    ap.add_argument("--max-norm-factor", type=float, default=None)
    ap.add_argument("--leak-c-values", default="0,1")
    ap.add_argument("--no-leak", action="store_true")
    ap.add_argument("--a-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--include-instance", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    p = preset_params(args.preset)
    sigma_factors = tuple(
        float(x) for x in args.sigma_factors.split(",") if x.strip())
    leak_c_values = tuple(
        int(x.strip()) for x in args.leak_c_values.split(",") if x.strip())
    result = run_ring_sampled_audit(
        p, a_seed=args.a_seed, message_seed=args.message_seed,
        sigma_factors=sigma_factors, sessions=args.sessions,
        max_norm_factor=args.max_norm_factor,
        include_leak=not args.no_leak,
        leak_c_values=leak_c_values, seed=args.seed,
        include_instance=args.include_instance,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.out is not None:
        write_new_json(args.out, result)
        print(f"saved: {args.out}")


if __name__ == "__main__":
    main()
