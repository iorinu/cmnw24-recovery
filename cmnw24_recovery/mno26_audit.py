"""MNO26 の緩和ノルム β_l* と SIS 格子の最短ベクトル上界を監査する。

MNO26 の RSS 抽出器が返す witness のノルム上限は

    β_l* = 2^{O(l(rκ)^4 log(rκ))} β0

としか書かれておらず、Big-O の定数は論文に明示されていない。このモジュールは
漸近形に定数 1 を置いた「ヒューリスティック」を計算し、論文パラメータの
安全性を評価したものではない。数値は必ず感度分析と一緒に読むこと。

主な比較:
- `λ1(Λ) ≤ sqrt(rnα) · q^{n/(rnα)}`（Minkowski 上界。α = ⌈log_δ q⌉）
- `q e_i ∈ ker A` は緩和関係のノルム `β_l*` では自明な解になるが、
  gadget 像が 0 なので binding 反例ではない。
- RUR 定理が使う SIS ノルム `2^{l+1}β0` は `β_l*` とは別物である。
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time
from pathlib import Path

from . import binding as B
from .field import is_prime, prev_prime
from .params import Params


def params_dict(p: Params) -> dict:
    return {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "tau": p.tau,
            "ell": p.ell, "delta": p.delta, "beta": p.beta,
            "alpha": p.alpha, "L": p.L, "beta0": p.beta0,
            "gadget_layout": p.gadget_layout}


def hnf_log2_estimate(p: Params, constant: float = 1.0) -> float:
    """補助行列 H の係数サイズ `2^{O(m^4 log m)}` のヒューリスティック。

    論文 Lemma 13 の `m` は `5rκ`（`rκ × 5rκ` の 0/1 行列の列数）。
    定数 1 は「Big-O の中身を 1 と置いた」という意味で、証明された上界ではない。
    """
    if constant < 0:
        raise ValueError("constant は非負")
    m = 5 * p.r * p.kappa
    return constant * (m ** 4) * math.log2(m)


def beta_star_log2_estimate(p: Params, hnf_constant: float = 1.0) -> float:
    """RSS 抽出 witness のノルム上限 `log2 β_l*` のヒューリスティック。

    各層で「H の係数サイズ」と「5rκ 個の和」が掛かるとみなし、ℓ 層分を足す。
    最後に初期 witness のノルム `β0` を掛ける。
    """
    m = 5 * p.r * p.kappa
    per_layer = math.log2(m) + hnf_log2_estimate(p, hnf_constant)
    return p.ell * per_layer + math.log2(p.beta0)


def minkowski_log2_l1_exact(p: Params) -> float:
    """`Λ = {x : A x = 0 mod q}` の Minkowski 上界 `sqrt(m)·q^{n/m}` の log2。

    `m = r n α`、`det(Λ) = q^n`。`q ≤ δ^α` なので、これは論文の
    `sqrt(rnα)·2^{1/r}` 以下である。
    """
    m = p.dims()["A"][1]
    return 0.5 * math.log2(m) + (p.n * math.log2(p.q)) / m


def minkowski_log2_l1_paper(p: Params) -> float:
    """論文の形 `sqrt(rnα)·2^{1/r}` の log2（q を使わない上界）。"""
    m = p.dims()["A"][1]
    return 0.5 * math.log2(m) + 1.0 / p.r


def rur_sis_log2_norm(p: Params) -> float:
    """RUR 定理が仮定する SIS ノルム `2^{ℓ+1}β0` の log2。"""
    return (p.ell + 1) + math.log2(p.beta0)


def audit_row(name: str, p: Params, hnf_constant: float = 1.0) -> dict:
    """1 パラメータ集合について、比較に必要な量をまとめる。"""
    m = p.dims()["A"][1]
    log2_q = math.log2(p.q)
    log2_beta = beta_star_log2_estimate(p, hnf_constant)
    log2_l1 = minkowski_log2_l1_exact(p)
    sis_norm = rur_sis_log2_norm(p)
    # n=1 の探索は最後の座標を解くので、成功確率は約 3/q（1 試行あたり）。
    n1_trials = (p.q / 3.0) if p.n == 1 else None
    return {
        "name": name,
        "params": params_dict(p),
        "m": m,
        "log2_q": round(log2_q, 6),
        "log2_beta_star_estimate": round(log2_beta, 3),
        "log2_beta_star_over_q": round(log2_beta - log2_q, 3),
        "hnf_constant": hnf_constant,
        "log2_hnf_estimate": round(hnf_log2_estimate(p, hnf_constant), 3),
        "log2_minkowski_l1_exact": round(log2_l1, 6),
        "log2_minkowski_l1_paper": round(minkowski_log2_l1_paper(p), 6),
        "log2_minkowski_over_beta0": round(log2_l1 - math.log2(p.beta0), 6),
        "log2_rur_sis_norm": round(sis_norm, 6),
        "log2_relaxation_gap_vs_rur_sis": round(log2_beta - sis_norm, 3),
        "q_le_beta_star": log2_q <= log2_beta,
        "q_le_rur_sis_norm": log2_q <= sis_norm,
        "q_e_i_in_relaxed_relation": log2_q <= log2_beta,
        "q_e_i_within_rur_sis_norm": log2_q <= sis_norm,
        "q_e_i_gadget_zero": True,
        "q_e_i_is_binding_collision": False,
        "expected_ternary_kernel_log2_count": round(m * math.log2(3) - p.n * log2_q, 3),
        "n1_expected_trials_log2": None if n1_trials is None else round(math.log2(n1_trials), 3),
        "minkowski_upper_below_beta0": log2_l1 < math.log2(p.beta0),
        "note": ("β_l* は Big-O の定数を 1 としたヒューリスティック。"
                 "q e_i は緩和関係の自明な解だが G(q e_i)=0 なので binding 反例ではない。"),
    }


def sensitivity_row(name: str, p: Params,
                    constants: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0)) -> dict:
    """H の定数を変えたときの `log2 β_l*` の感度。"""
    return {
        "name": name,
        "log2_beta_star_by_hnf_constant": {
            str(c): round(beta_star_log2_estimate(p, c), 3) for c in constants
        },
    }


def preset_params() -> dict[str, Params]:
    """実験用のパラメータ集合。論文 Table 1 の値ではない。"""
    return {
        "toy_q2000003": Params(q=2_000_003, n=1, r=32, kappa=1, tau=1,
                               ell=2, delta=2, beta=1),
        "toy_q67108859": Params(q=67_108_859, n=1, r=32, kappa=1, tau=1,
                                ell=2, delta=2, beta=1),
        "illustrative_64bit_n8": Params(q=prev_prime(2**64), n=8, r=8, kappa=8,
                                        tau=1, ell=3, delta=2, beta=1),
        "illustrative_64bit_r32_k4": Params(q=prev_prime(2**64), n=4, r=32, kappa=4,
                                            tau=1, ell=2, delta=2, beta=1),
    }


def run_audit(presets: dict[str, Params] | None = None,
              hnf_constant: float = 1.0) -> dict:
    presets = preset_params() if presets is None else presets
    return {
        "paper": {
            "label": "MNO26",
            "authors": ["Varun Maram", "Ngoc Khanh Nguyen", "George O'Rourke"],
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "scope": ("β_l* と Minkowski 上界の数値監査。論文パラメータの安全性評価ではなく、"
                  "Big-O の定数を 1 としたヒューリスティック。"),
        "caveats": [
            "β_l* の定数は論文に明示されていない。数値は感度分析と一緒に読むこと。",
            "Minkowski 上界は最短ベクトルの存在上界であり、β0 以下のベクトルの存在を保証しない。",
            "q e_i は緩和関係の自明な解だが G(q e_i)=0 なので binding 反例ではない。",
            "RUR の SIS ノルム 2^{ℓ+1}β0 と RSS の β_l* は別物である。",
        ],
        "rows": [audit_row(name, p, hnf_constant) for name, p in presets.items()],
        "sensitivity": [sensitivity_row(name, p) for name, p in presets.items()],
    }


def _params_from_args(a) -> Params:
    if not is_prime(a.q):
        raise SystemExit(f"q={a.q} は素数でない")
    if min(a.n, a.r, a.kappa, a.tau, a.delta) < 1 or a.r < 2 or a.delta < 2 or a.ell < 0:
        raise SystemExit("r ≥ 2, δ ≥ 2, n・κ・τ ≥ 1, ℓ ≥ 0 が必要")
    return Params(q=a.q, n=a.n, r=a.r, kappa=a.kappa, tau=a.tau,
                  ell=a.ell, delta=a.delta, beta=a.beta)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_audit",
        description="MNO26 の β_l* / Minkowski 上界の数値監査",
    )
    ap.add_argument("--preset", choices=("all", "toy", "illustrative"), default="all")
    ap.add_argument("--q", type=int)
    ap.add_argument("--n", type=int)
    ap.add_argument("--r", type=int)
    ap.add_argument("--kappa", type=int)
    ap.add_argument("--tau", type=int, default=1)
    ap.add_argument("--ell", type=int)
    ap.add_argument("--delta", type=int, default=2)
    ap.add_argument("--beta", type=int, default=1)
    ap.add_argument("--hnf-constant", type=float, default=1.0)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    if a.q is not None:
        p = _params_from_args(a)
        presets = {"custom": p}
    else:
        all_presets = preset_params()
        if a.preset == "toy":
            presets = {k: v for k, v in all_presets.items() if k.startswith("toy")}
        elif a.preset == "illustrative":
            presets = {k: v for k, v in all_presets.items() if k.startswith("illustrative")}
        else:
            presets = all_presets
    result = run_audit(presets, a.hnf_constant)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "決定的な数値監査。乱数は使わない。β_l* はヒューリスティック。",
    }
    for row in result["rows"]:
        print(json.dumps({
            "name": row["name"],
            "q": row["params"]["q"], "n": row["params"]["n"],
            "r": row["params"]["r"], "kappa": row["params"]["kappa"],
            "ell": row["params"]["ell"],
            "log2_q": row["log2_q"],
            "log2_beta_star": row["log2_beta_star_estimate"],
            "log2_l1": row["log2_minkowski_l1_exact"],
            "q<=beta*": row["q_le_beta_star"],
            "q<=SIS": row["q_le_rur_sis_norm"],
        }, ensure_ascii=False))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
