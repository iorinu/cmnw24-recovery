"""MNO26 の Fischlin proof transcript leak 監査（B の toy 監査）。

chapter §3 の transform では、最終 proof は `t` 個の base protocol transcript
`(π_1, ..., π_t)` と challenge index `(j_1, ..., j_t)` を含む。§5.3 では
`t ∈ O(n)` と選ぶ。base protocol は ZK ではないので、各 transcript の
最初の prover message は `y_0 = s_0` を平文で含む。したがって proof から
`t` 個分の `s_0` が漏れる。

ここでは実際の proof-of-work tree や Fiat-Shamir の `F_m` は実装せず、
「同じ statement/witness に対する t 個の受理済み base transcript」を
独立な challenge で生成して、公開情報だけで何層まで復元できるかを調べる。
これは B の leak 監査であり、MNO26 の full version の ZK variant や
Fischlin transform 全体の実装ではない。
"""

from __future__ import annotations

import argparse
import json
import platform
import random
import sys
import time
from pathlib import Path

from . import binding as B
from .field import IncrementalEchelon
from .kron import apply_CT_kron_I, apply_I_kron_M, gadget
from .params import Params
from .scheme import (
    Statement,
    Transcript,
    Witness,
    evaluate,
    make_instance,
    open_check,
    run_session,
    verify,
)


def preset_params() -> dict[str, Params]:
    """B の監査に使う toy パラメータ。論文のパラメータではない。"""
    return {
        "toy_r2_k1_l2": Params(q=67_108_859, n=1, r=2, kappa=1, tau=1,
                               ell=2, delta=2, beta=1),
        "toy_r4_k2_l2": Params(q=67_108_859, n=1, r=4, kappa=2, tau=1,
                               ell=2, delta=2, beta=1),
    }


def _challenge_fn(p: Params, rng: random.Random):
    """1 transcript 分の challenge 列を独立一様に生成する。"""

    def fn(_i: int) -> list[list[int]]:
        return [[rng.randrange(2) for _ in range(p.kappa)]
                for _ in range(p.r * p.kappa)]

    return fn


def generate_transcripts(p: Params, stmt: Statement, wit: Witness,
                         count: int, seed: int) -> list[Transcript]:
    """同じ witness で count 個の受理済み base transcript を作る。"""
    if count < 1:
        raise ValueError("count ≥ 1 が必要")
    rng = random.Random(seed)
    out: list[Transcript] = []
    for _ in range(count):
        tr = run_session(p, stmt, wit, _challenge_fn(p, rng))
        ok, reason = verify(p, stmt, tr)
        if not ok:
            raise RuntimeError(f"generated transcript was rejected: {reason}")
        out.append(tr)
    return out


def _apply_layer_map(p: Params, challenges: list[list[list[int]]],
                     j: int, s_j: list[int]) -> list[int]:
    """元の層 `s_j` を、j 回折り畳んだ `y_j` に写す。

    `s_j` から `y_j` へは C_1, ..., C_j を順に
    `(C_l^T ⊗ I_{r^{j-l+1} n τ α})` として掛ける。
    """
    if j < 0 or j > len(challenges):
        raise ValueError("j が challenge 列の長さを超えている")
    v = [x % p.q for x in s_j]
    for l in range(1, j + 1):
        b = p.r ** (j - l + 1) * p.n * p.tau * p.alpha
        v = apply_CT_kron_I(challenges[l - 1], v, b, p.q)
    return v


def _layer_design(p: Params, challenges: list[list[list[int]]],
                  j: int) -> list[list[int]]:
    """`y_j = M s_j` の行列 M（y_len × s_len(j)）を行ごとに返す。"""
    s_dim = p.s_len(j)
    y_dim = p.dims()["y"]
    columns: list[list[int]] = []
    for c in range(s_dim):
        basis = [0] * s_dim
        basis[c] = 1
        out = _apply_layer_map(p, challenges, j, basis)
        if len(out) != y_dim:
            raise RuntimeError(f"layer map produced {len(out)} values, expected {y_dim}")
        columns.append(out)
    return [[columns[c][o] for c in range(s_dim)] for o in range(y_dim)]


def recover_s0(p: Params, stmt: Statement,
               transcripts: list[Transcript]) -> dict:
    """最初の prover message から `s_0` を公開復元する。"""
    if not transcripts:
        raise ValueError("transcripts が空")
    s0 = [x % p.q for x in transcripts[0].y[0]]
    same_across = all([x % p.q for x in tr.y[0]] == s0 for tr in transcripts)
    a_ok = apply_I_kron_M(stmt.A, s0, p.q) == [x % p.q for x in stmt.t]
    norm_ok = max((abs(x) for x in s0), default=0) <= p.beta0
    return {
        "j": 0,
        "status": "recovered" if (same_across and a_ok and norm_ok) else "rejected",
        "rank": p.s_len(0),
        "full_rank": p.s_len(0),
        "nullity": 0,
        "equations": len(transcripts) * p.dims()["y"],
        "first_full_at": 0,
        "required_t_by_count": 1,
        "s0": s0,
        "same_across_transcripts": same_across,
        "public_commitment_check": a_ok,
        "norm_ok": norm_ok,
        "note": "y_0 をそのまま読む。線形方程式は解いていない。",
    }


def recover_layer(p: Params, transcripts: list[Transcript], j: int) -> dict:
    """`y_j` の t 本の方程式から `s_j` を mod q で解く。"""
    s_dim = p.s_len(j)
    y_dim = p.dims()["y"]
    e = IncrementalEchelon(s_dim, p.q)
    first_full: int | None = None
    for k, tr in enumerate(transcripts):
        design = _layer_design(p, tr.C, j)
        target = [x % p.q for x in tr.y[j]]
        for o in range(y_dim):
            e.add(design[o] + [target[o]])
        if e.rank == s_dim and first_full is None:
            first_full = k
    base = {
        "j": j,
        "rank": e.rank,
        "full_rank": s_dim,
        "nullity": s_dim - e.rank,
        "equations": len(transcripts) * y_dim,
        "first_full_at": first_full,
        "required_t_by_count": p.r ** j,
        "inconsistent": e.inconsistent,
    }
    if e.inconsistent:
        base["status"] = "inconsistent"
        return base
    if e.rank < s_dim:
        base["status"] = "rank_deficient"
        return base
    solution = e.solve()
    if solution is None:
        base["status"] = "rank_deficient"
        return base
    s_j = [solution[c][0] % p.q for c in range(s_dim)]
    public_ok = all(
        _apply_layer_map(p, tr.C, j, s_j) == [x % p.q for x in tr.y[j]]
        for tr in transcripts
    )
    norm_ok = max((abs(x) for x in s_j), default=0) <= p.beta0
    base.update({
        "status": "recovered" if (public_ok and norm_ok) else "rejected",
        "s_j": s_j,
        "public_equation_check": public_ok,
        "norm_ok": norm_ok,
    })
    return base


def recover_fischlin_witness(p: Params, stmt: Statement,
                             transcripts: list[Transcript]) -> dict:
    """公開 transcript だけで s_0, ..., s_ell を順に復元する。"""
    s0_info = recover_s0(p, stmt, transcripts)
    layers: list[dict] = [s0_info]
    for j in range(1, p.ell + 1):
        layers.append(recover_layer(p, transcripts, j))
    recovered_layers = [layer["j"] for layer in layers
                        if layer["status"] == "recovered"]
    all_recovered = len(recovered_layers) == p.ell + 1
    f = None
    public_relation = False
    relation_reason = "not checked"
    if all_recovered:
        s = [layers[0]["s0"]] + [layer["s_j"] for layer in layers[1:]]
        f = gadget(s[-1], p.n, p.alpha, p.delta, p.q, p.gadget_layout)
        open_ok = open_check(p, stmt.A, stmt.t, f, s)
        eval_ok = evaluate(p, stmt.X, f) == [x % p.q for x in stmt.u]
        public_relation = open_ok and eval_ok
        relation_reason = "open and evaluation accepted" if public_relation else "relation rejected"
    if not s0_info["status"] == "recovered":
        status = "s0_not_recovered"
    elif all_recovered:
        status = "full_witness_recovered"
    elif len(recovered_layers) > 1:
        status = "partial_recovery"
    else:
        status = "s0_leak_only"
    return {
        "t": len(transcripts),
        "status": status,
        "recovered_layers": recovered_layers,
        "all_layers_recovered": all_recovered,
        "required_t_full_by_count": p.r ** p.ell,
        "t_ge_required_by_count": len(transcripts) >= p.r ** p.ell,
        "layers": layers,
        "f": f,
        "public_relation_holds": public_relation,
        "public_relation_reason": relation_reason,
    }


def _truth_check(p: Params, wit: Witness, recovery: dict) -> dict:
    """実験 runner だけが真の witness と比較する（復元器には渡さない）。"""
    matches = []
    for layer in recovery["layers"]:
        if layer["status"] != "recovered":
            continue
        if layer["j"] == 0:
            got = layer["s0"]
            want = wit.s[0]
        else:
            got = layer["s_j"]
            want = wit.s[layer["j"]]
        matches.append({"j": layer["j"], "matches_truth": got == want})
    f_matches = recovery["f"] == wit.f if recovery["f"] is not None else None
    return {
        "layer_matches": matches,
        "all_recovered_layers_match_truth": all(x["matches_truth"] for x in matches),
        "f_matches_truth": f_matches,
        "full_witness_matches_truth": (
            recovery["all_layers_recovered"] and
            all(x["matches_truth"] for x in matches) and f_matches
        ),
    }


def run_fischlin_leak_audit(p: Params, t_values: tuple[int, ...] = (1, 2, 4),
                            seed: int = 20261213,
                            check_truth: bool = True) -> dict:
    """同じ instance に対して t を変え、何層まで公開復元できるか記録する。"""
    if not t_values or any(t < 1 for t in t_values):
        raise ValueError("t_values は 1 以上の整数が必要")
    rng = random.Random(seed)
    stmt, wit = make_instance(p, rng)
    transcripts = generate_transcripts(p, stmt, wit, max(t_values), seed ^ 0x46534C)
    rows = []
    for t in sorted(set(t_values)):
        prefix = transcripts[:t]
        recovery = recover_fischlin_witness(p, stmt, prefix)
        row = {
            "t": t,
            "t_over_n": round(t / p.n, 6),
            "recovery": {k: v for k, v in recovery.items() if k != "f"},
            "truth_check": _truth_check(p, wit, recovery) if check_truth else None,
        }
        rows.append(row)
    return {
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "params": {
            "q": p.q,
            "n": p.n,
            "r": p.r,
            "kappa": p.kappa,
            "tau": p.tau,
            "ell": p.ell,
            "delta": p.delta,
            "beta0": p.beta0,
            "alpha": p.alpha,
            "L": p.L,
            "s_lengths": [p.s_len(j) for j in range(p.ell + 1)],
            "y_length": p.dims()["y"],
        },
        "model": {
            "challenge": "各 transcript の C_1..C_ell を独立一様に生成",
            "transcripts": "同じ statement/witness の受理済み base transcript を t 個",
            "not_implemented": [
                "Fiat-Shamir の F_m と H の proof-of-work tree",
                "Fischlin transform の final proof と challenge index",
                "full version の ZK/masking variant",
            ],
        },
        "rows": rows,
        "caveats": [
            "t 個の独立 transcript は Fischlin proof の構造を単純化したモデルで、実際の F_m や proof-of-work tree ではない。",
            "base protocol の y_0 = s_0 漏洩を見る監査で、full version の ZK variant には適用していない。",
            "t ∈ O(n) と r^ell = L/(rκn) の比較は漸近的な目安で、定数や実際の rank は toy で測った値。",
            "完全復元に必要な t ≥ r^ell は次元からの必要条件で、十分条件ではない。toy では rank を実測している。",
            "論文パラメータの破りでも、Fischlin transform 全体の反例でもない。",
        ],
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_fischlin_leak",
        description="MNO26 の Fischlin transcript leak の toy 監査",
    )
    ap.add_argument("--preset", default="toy_r2_k1_l2",
                    choices=sorted(preset_params()))
    ap.add_argument("--t-values", default="1,5,16",
                    help="カンマ区切りの transcript 数")
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    p = preset_params()[a.preset]
    t_values = tuple(int(x) for x in a.t_values.split(",") if x.strip())
    t0 = time.perf_counter()
    result = run_fischlin_leak_audit(p, t_values=t_values, seed=a.seed)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "toy の公開復元監査。ベンチマークではない。",
    }
    print(json.dumps({
        row["t"]: {
            "status": row["recovery"]["status"],
            "recovered_layers": row["recovery"]["recovered_layers"],
            "required_t_full_by_count": row["recovery"]["required_t_full_by_count"],
            "public_relation_holds": row["recovery"]["public_relation_holds"],
            "full_witness_matches_truth": (
                row["truth_check"]["full_witness_matches_truth"]
                if row["truth_check"] is not None else None
            ),
            "layers": [
                {
                    "j": layer["j"],
                    "status": layer["status"],
                    "rank": layer["rank"],
                    "full_rank": layer["full_rank"],
                    "first_full_at": layer["first_full_at"],
                }
                for layer in row["recovery"]["layers"]
            ],
        }
        for row in result["rows"]
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
