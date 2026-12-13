"""MNO26 の proof size・prover/verifier 演算数の監査（F の toy 監査）。

`β_l*` は §5.3 の proof size 式に直接現れない。論文の漸近選択
`q = poly(β_l*)` を通して
- `log q`（各 `v_i` のビット数）
- `α = ceil(log_δ q)`（各 `y_i` の長さと `A` の列数）
- したがって proof size、commit 演算数、検証演算数
に影響する。ここでは実装した式に数値を入れ、

1. 実際の q での proof size・演算数
2. q のビット長をヒューリスティック `log2 β_l*` にした場合の感度
3. `ℓ` を変えたときの `L` と proof/ops の増え方

を記録する。実測時間は小さい toy の `commit` と 1 セッションだけで、
ベンチマークではない。論文パラメータの性能評価ではない。
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import random
import sys
import time
from pathlib import Path

from . import binding as B
from .cost import estimate
from .field import prev_prime
from .mno26_audit import beta_star_log2_estimate
from .params import Params
from .scheme import commit, make_instance, run_session, setup, verify


def preset_params() -> dict[str, Params]:
    """F の監査に使うパラメータ集合。論文の Table 1 の値ではない。"""
    q = 67_108_859
    q64 = prev_prime(1 << 64)
    return {
        "toy_r2_k1_l2": Params(q, 1, 2, 1, 1, 2, 2, 1),
        "toy_r2_k1_l4": Params(q, 1, 2, 1, 1, 4, 2, 1),
        "toy_r2_k1_l10": Params(q, 1, 2, 1, 1, 10, 2, 1),
        "toy_r4_k2_l2": Params(q, 1, 4, 2, 1, 2, 2, 1),
        "toy_r4_k2_l3": Params(q, 1, 4, 2, 1, 3, 2, 1),
        "toy_r8_k4_l2": Params(q, 1, 8, 4, 1, 2, 2, 1),
        "illustrative_64bit_n8_r8_k8_l3": Params(q64, 8, 8, 8, 1, 3, 2, 1),
        "illustrative_64bit_n4_r32_k4_l2": Params(q64, 4, 32, 4, 1, 2, 2, 1),
    }


def _alpha_for_q_bits(p: Params, q_bits: float) -> int:
    if p.delta < 2:
        raise ValueError("delta ≥ 2 が必要")
    return max(1, math.ceil(q_bits / math.log2(p.delta)))


def proof_bits_at_q_bits(p: Params, q_bits: float) -> int:
    """`log2 q = q_bits` としたときの §5.3 proof size（ビット）。

    `q` を変えると `α` と `y_i` の長さも変わるため、`p` の値ではなく
    `q_bits` から `α` を計算し直す。q 自体は作らない。
    """
    if q_bits <= 0:
        raise ValueError("q_bits > 0 が必要")
    alpha = _alpha_for_q_bits(p, q_bits)
    y_len = p.r * p.kappa * p.n * p.tau * alpha
    v_len = p.r * p.kappa * p.n * p.tau
    total = 0
    for i in range(p.ell + 1):
        total += y_len * math.ceil(math.log2(p.beta_y(i)))
        total += v_len * math.ceil(q_bits)
    return total


def commit_bits_at_q_bits(p: Params, q_bits: float) -> int:
    return p.dims()["t"] * math.ceil(q_bits)


def _commit_ops(p: Params) -> int:
    """`commit` で `A` を各 `s_j` に掛ける要素演算数の概算。

    `s_j` の長さは `r^{j+1}κnτα`、`A` は `n × r n α` なので、
    各層のブロック数は `r^j κτ`。j=0..ℓ の和を取る。
    """
    blocks = sum(p.r ** j for j in range(p.ell + 1))
    return p.kappa * p.tau * p.n * (p.r * p.n * p.alpha) * blocks


def _verifier_ops(p: Params) -> int:
    """`verify` の要素演算数の概算（線形演算のみ）。

    - 各 i で `(I⊗A) y_i` を計算する。y_i のブロック数は κτ。
    - i<ℓ で `(I⊗X_{ℓ-i}) v_i` を計算する。v_i のブロック数は κn。
    """
    a_ops = p.kappa * p.tau * p.n * (p.r * p.n * p.alpha)
    x_ops = p.r * p.kappa * p.n * p.tau * p.tau
    return (p.ell + 1) * a_ops + p.ell * x_ops


def _measure(p: Params) -> dict:
    """小さい toy で commit と 1 セッションの wall-clock を測る。"""
    rng = random.Random(20261213 ^ (p.L << 4) ^ p.ell)
    A = setup(p, rng)
    f = [rng.randrange(p.q) for _ in range(p.L)]
    t0 = time.perf_counter()
    commit(p, A, f)
    commit_seconds = time.perf_counter() - t0

    stmt, wit = make_instance(p, rng)
    challenge_rng = random.Random(0x4D4E4F ^ p.ell)

    def challenge_fn(_i: int) -> list[list[int]]:
        return [[challenge_rng.randrange(2) for _ in range(p.kappa)]
                for _ in range(p.r * p.kappa)]

    t0 = time.perf_counter()
    tr = run_session(p, stmt, wit, challenge_fn)
    session_seconds = time.perf_counter() - t0
    ok, reason = verify(p, stmt, tr)
    return {
        "commit_seconds": commit_seconds,
        "session_seconds": session_seconds,
        "verified": ok,
        "verify_reason": reason,
        "note": "1 回だけの wall-clock。ベンチマークではない。",
    }


def audit_row(name: str, p: Params, beta_hnf_constant: float = 1.0) -> dict:
    d = p.dims()
    q_bits = math.log2(p.q)
    proof_bits = p.proof_bits_formula()
    commit_bits = commit_bits_at_q_bits(p, q_bits)
    beta_star_bits = beta_star_log2_estimate(p, beta_hnf_constant)
    scenario_q_bits = max(1.0, beta_star_bits)
    scenario_proof = proof_bits_at_q_bits(p, scenario_q_bits)
    scenario_commit = commit_bits_at_q_bits(p, scenario_q_bits)
    commit_ops = _commit_ops(p)
    session_ops = estimate(p)["prover_ops_per_session"]
    verifier_ops = _verifier_ops(p)
    return {
        "name": name,
        "params": {
            "q": p.q,
            "q_bits": round(q_bits, 6),
            "n": p.n,
            "r": p.r,
            "kappa": p.kappa,
            "tau": p.tau,
            "ell": p.ell,
            "delta": p.delta,
            "alpha": p.alpha,
            "L": p.L,
            "log2_L": round(math.log2(p.L), 6),
        },
        "sizes": {
            "commit_bits": commit_bits,
            "proof_bits": proof_bits,
            "proof_plus_commit_bits": proof_bits + commit_bits,
            "proof_bits_per_L": round(proof_bits / p.L, 6),
            "commit_bits_per_L": round(commit_bits / p.L, 6),
            "y_len": d["y"],
            "v_len": d["v"],
            "transcript_entries": (p.ell + 1) * (d["y"] + d["v"]),
        },
        "ops": {
            "commit_ops": commit_ops,
            "session_ops": session_ops,
            "verifier_ops": verifier_ops,
            "prover_total_ops": commit_ops + session_ops,
            "commit_ops_per_L": round(commit_ops / p.L, 6),
            "session_ops_per_L": round(session_ops / p.L, 6),
            "verifier_ops_per_L": round(verifier_ops / p.L, 6),
        },
        "beta": {
            "log2_beta0": round(math.log2(p.beta0), 6),
            "log2_beta_y_ell": round(math.log2(p.beta_y(p.ell)), 6),
            "log2_beta_star_estimate": round(beta_star_bits, 3),
            "beta_star_q_bits_over_q_bits": round(beta_star_bits - q_bits, 3),
            "q_bits_ge_beta_star_estimate": q_bits >= beta_star_bits,
            "q_bits_ge_beta_y_ell": q_bits >= math.ceil(math.log2(p.beta_y(p.ell))),
            "hnf_constant": beta_hnf_constant,
        },
        "if_q_bits_near_beta_star": {
            "q_bits": round(scenario_q_bits, 3),
            "alpha": _alpha_for_q_bits(p, scenario_q_bits),
            "commit_bits": scenario_commit,
            "proof_bits": scenario_proof,
            "proof_bits_over_L": round(scenario_proof / p.L, 6),
            "proof_inflation_factor": (round(scenario_proof / proof_bits, 6)
                                       if proof_bits else None),
            "commit_inflation_factor": (round(scenario_commit / commit_bits, 6)
                                        if commit_bits else None),
            "note": "q のビット長をヒューリスティック log2 β_l* に置いた仮想値。",
        },
        "caveats": [
            "proof size 式は §5.3 の base protocol のもので、Fischlin transform 後の t 個の transcript は含まない。",
            "proof_bits は §5.3 の式をそのまま使い、β_y(i)=1 の層では ceil(log2 1)=0 と数える。符号付き要素の実際のエンコード長ではない。",
            "ops は行列・ベクトル演算の概算で、gadget 逆変換・乱数生成・ハッシュ・ノルム検査、定数倍、メモリ、実装言語の速度を含まない。",
            "if_q_bits_near_beta_star は q=poly(β_l*) を定数 1 で読んだ仮想値で、論文の具体的な選択ではない。",
        ],
    }


def run_runtime_audit(names: tuple[str, ...] | None = None,
                      measure: bool = True,
                      beta_hnf_constant: float = 1.0) -> dict:
    presets = preset_params()
    chosen = tuple(presets) if names is None else names
    unknown = [x for x in chosen if x not in presets]
    if unknown:
        raise ValueError(f"unknown preset: {unknown}")
    rows = [audit_row(name, presets[name], beta_hnf_constant) for name in chosen]
    measurements = {name: _measure(presets[name]) for name in chosen} if measure else {}
    return {
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "scope": ("実装パラメータの式に数値を入れた proof size・演算数の監査。"
                  "実測時間は小さい toy の commit と 1 セッションのみ。"),
        "rows": rows,
        "measurements": measurements,
        "caveats": [
            "論文 Table 1 は漸近選択であり、ここで使う q,n,r,κ,ℓ は toy または式の挙動を見るための例。",
            "β_l* は Big-O の定数を 1 としたヒューリスティックで、証明された上界ではない。",
            "ops は定数倍を含まない要素演算数で、実測時間のスケーリングを主張しない。",
            "proof size は §5.3 の base protocol で、Fischlin transform の proof（t 個の transcript）ではない。",
            "proof_bits は β_y(i)=1 の層を 0 bit と数える論文式の再現で、実際の符号付きエンコード長ではない。",
            "論文パラメータの性能評価でも、実装のベンチマークでもない。",
        ],
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_runtime_audit",
        description="MNO26 の proof size・prover/verifier 演算数の toy 監査",
    )
    ap.add_argument("--presets", default="all",
                    help="カンマ区切りの preset 名、または all")
    ap.add_argument("--hnf-constant", type=float, default=1.0,
                    help="β_l* ヒューリスティックの HNF 定数")
    ap.add_argument("--no-measure", action="store_true",
                    help="wall-clock の実測を行わない")
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    presets = preset_params()
    names = tuple(presets) if a.presets == "all" else tuple(
        x.strip() for x in a.presets.split(",") if x.strip())
    t0 = time.perf_counter()
    result = run_runtime_audit(names, measure=not a.no_measure,
                               beta_hnf_constant=a.hnf_constant)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "proof size・演算数の式監査。実測時間は小さい toy の 1 回だけ。",
    }
    print(json.dumps({
        row["name"]: {
            "L": row["params"]["L"],
            "log2_L": row["params"]["log2_L"],
            "q_bits": row["params"]["q_bits"],
            "alpha": row["params"]["alpha"],
            "proof_bits": row["sizes"]["proof_bits"],
            "proof_bits_per_L": row["sizes"]["proof_bits_per_L"],
            "commit_ops_per_L": row["ops"]["commit_ops_per_L"],
            "session_ops_per_L": row["ops"]["session_ops_per_L"],
            "verifier_ops_per_L": row["ops"]["verifier_ops_per_L"],
        }
        for row in result["rows"]
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
