"""MNO26 commitment の非ゼロ `t` に対する短い Δ 衝突（A2b）。

既存の kernel 攻撃は `t = 0` のゼロコミットメントに限定されている。ここでは
`A Δ = 0`、`G Δ ≠ 0`、`‖Δ‖∞ ≤ β0` を満たす Δ を、正直な opening の最上層
`s_ℓ` に足す。`A Δ = 0` なので下位層と `t` は変わらず、`f' = f + GΔ` が別の
opening になる。

ただし検証者は全層に `‖s_j‖∞ ≤ β0` を要求する。ランダムな `f` の `s_ℓ` は
Δ の support と重なり、`s_ℓ + Δ` のノルムが β0 を超えやすい。このモジュールでは

1. Δ の support 上で `s_ℓ` を 0 にした witness を作り、非ゼロ `t` に対する
   衝突が実際に受理されることを確認する。
2. ランダムな正直 witness ではノルム検査が障害になることを別途記録する。

toy の `random.Random` による実験であり、論文パラメータの binding 破りではない。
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
from .field import is_prime
from .kron import gadget
from .mno26_eval_collision import polynomial_coefficients, roots_mod_prime
from .params import Params
from .scheme import commit, evaluate, open_check, univariate_points


def _params_dict(p: Params) -> dict:
    return {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "tau": p.tau,
            "ell": p.ell, "delta": p.delta, "beta": p.beta,
            "alpha": p.alpha, "L": p.L, "beta0": p.beta0}


def _judge_summary(judged: dict) -> dict:
    sis = judged.get("sis") or {}
    return {
        "binding_broken": judged.get("binding_broken"),
        "reason": judged.get("reason"),
        "open_check": judged.get("open_check"),
        "independent_check_ok": [x.get("ok") for x in judged.get("independent_check") or []],
        "sis": {k: sis.get(k) for k in
                ("ok", "layer_j", "delta_norm", "bound_2beta", "delta_nonzero",
                 "kernel_ok", "G_differs")},
    }


def _validate_delta(p: Params, A, delta: list[int]) -> None:
    m = p.dims()["A"][1]
    if len(delta) != m:
        raise ValueError(f"Δ の長さが {m} でない")
    if any(not isinstance(x, int) or isinstance(x, bool) for x in delta):
        raise ValueError("Δ は整数の列でなければならない")
    if max((abs(x) for x in delta), default=0) > p.beta0:
        raise ValueError("‖Δ‖∞ が β0 を超えている")
    if not any(delta):
        raise ValueError("Δ がゼロ")
    if any(sum(int(a) * int(x) for a, x in zip(row, delta)) % p.q for row in A):
        raise ValueError("A Δ ≠ 0 (mod q)")
    if not any(x % p.q for x in gadget(delta, p.n, p.alpha, p.delta, p.q, p.gadget_layout)):
        raise ValueError("G Δ = 0 (mod q)")


def add_top_delta(p: Params, A, f: list[int], delta: list[int]):
    """正直な opening の最上層に Δ を足した別 opening を作る。

    下位層は変えない。`A Δ = 0` なので `t` は変わらない。
    返り値: (t, op0, op1, top_norm_before, top_norm_after, overlap)
    """
    t, s = commit(p, A, f)
    s = [list(layer) for layer in s]
    m = p.dims()["A"][1]
    top = s[p.ell]
    overlap = sum(1 for i in range(m) if top[i] != 0 and delta[i] != 0)
    s1 = [list(layer) for layer in s]
    for i, x in enumerate(delta):
        s1[p.ell][i] += x
    f1 = gadget(s1[p.ell], p.n, p.alpha, p.delta, p.q, p.gadget_layout)
    op0 = B.Opening.of(f, s)
    op1 = B.Opening.of(f1, s1)
    return (t, op0, op1,
            max((abs(x) for x in top), default=0),
            max((abs(x) for x in s1[p.ell]), default=0),
            overlap)


def run_nonzero_commitment_attack(p: Params, delta: list[int],
                                  setup_seed: int = 0, witness_seed: int = 7,
                                  random_attempts: int = 8,
                                  checker: str = "blockwise",
                                  point: int | None = None,
                                  root_seed: int = 0) -> dict:
    if p.tau != 1 or p.kappa != 1 or p.n != 1:
        raise ValueError("same-u の検査は n=κ=τ=1 専用")
    setup = B.random_setup(p, setup_seed)
    A = setup.A_list()
    _validate_delta(p, A, delta)

    # 1. Δ の support を避けた witness で、非ゼロ t の衝突を作る。
    rng = random.Random(witness_seed)
    m = p.dims()["A"][1]
    support = {i for i in range(m) if delta[i] != 0}
    crafted = None
    for _ in range(32):
        s_top = [0 if i in support else rng.randrange(p.delta)
                 for i in range(p.s_len(p.ell))]
        f = gadget(s_top, p.n, p.alpha, p.delta, p.q, p.gadget_layout)
        t, s = commit(p, A, f)
        if not any(x % p.q for x in t):
            continue
        top = s[p.ell]
        overlap = sum(1 for i in range(m) if top[i] != 0 and delta[i] != 0)
        s1 = [list(layer) for layer in s]
        for i, x in enumerate(delta):
            s1[p.ell][i] += x
        f1 = gadget(s1[p.ell], p.n, p.alpha, p.delta, p.q, p.gadget_layout)
        op0 = B.Opening.of(f, s)
        op1 = B.Opening.of(f1, s1)
        judged = B.judge_binding(p, setup, t, op0, op1, checker=checker)
        diff = [(b - a) % p.q for a, b in zip(op0.f, op1.f)]
        roots = []
        same_u = False
        chosen_point = None
        u0 = u1 = None
        if any(diff):
            roots = roots_mod_prime(polynomial_coefficients(p, diff), p.q,
                                    seed=root_seed)
            if point is not None:
                z = point % p.q
                if z in roots:
                    chosen_point = z
                else:
                    roots = [x for x in roots if x != z]
                    chosen_point = z
            elif roots:
                chosen_point = roots[0]
            if chosen_point is not None:
                X = univariate_points(p, chosen_point)
                u0 = evaluate(p, X, list(op0.f))
                u1 = evaluate(p, X, list(op1.f))
                same_u = [x % p.q for x in u0] == [x % p.q for x in u1]
        crafted = {
            "t": list(t),
            "t_nonzero": any(x % p.q for x in t),
            "top_norm_before": max((abs(x) for x in top), default=0),
            "top_norm_after": max((abs(x) for x in s1[p.ell]), default=0),
            "support_overlap": overlap,
            "f_distinct_mod_q": [x % p.q for x in op0.f] != [x % p.q for x in op1.f],
            "judge": _judge_summary(judged),
            "accepted": judged.get("binding_broken", False),
            "same_u_roots": roots,
            "point": chosen_point,
            "u0": u0,
            "u1": u1,
            "same_u": same_u,
        }
        break
    if crafted is None:
        raise RuntimeError("非ゼロ t の crafted witness を作れなかった")

    # 2. ランダムな正直 witness では、Δ の support との重なりで β0 を超えやすい。
    random_rng = random.Random(witness_seed + 1)
    random_results = []
    random_successes = 0
    for _ in range(random_attempts):
        f = [random_rng.randrange(p.q) for _ in range(p.L)]
        t, op0, op1, before, after, overlap = add_top_delta(p, A, f, delta)
        valid = bool(open_check(p, A, t, list(op1.f), [list(x) for x in op1.s]))
        if valid and [x % p.q for x in op0.f] != [x % p.q for x in op1.f]:
            random_successes += 1
        random_results.append({
            "t_nonzero": any(x % p.q for x in t),
            "top_norm_before": before,
            "top_norm_after": after,
            "support_overlap": overlap,
            "opening_valid": valid,
        })

    return {
        "status": ("nonzero_t_same_u_both_accepted"
                   if crafted["accepted"] and crafted["same_u"]
                   else "nonzero_t_binding_broken_no_same_u"
                   if crafted["accepted"]
                   else "not_observed"),
        "found": bool(crafted["accepted"] and crafted["same_u"]),
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "params": _params_dict(p),
        "setup": {"kind": setup.kind, "seed": setup.seed},
        "delta": {"norm": max((abs(x) for x in delta), default=0),
                  "support_size": len(support), "length": len(delta)},
        "same_u": crafted["same_u"],
        "point": crafted["point"],
        "crafted": crafted,
        "random_honest": {
            "attempts": random_attempts,
            "successes": random_successes,
            "results": random_results,
            "note": ("Δ が密な場合、ランダムな s_ℓ は support 上で重なり、"
                     "s_ℓ + Δ のノルムが β0 を超える。"),
        },
        "scope": ("toy の n=1 における非ゼロ t 衝突。Δ の support を避けるよう"
                  "witness を選んでいる。論文パラメータの binding 破りではない。"),
        "caveats": [
            "A2b は攻撃者が witness を選べるモデルでの構成であり、ランダムな正直 witness 一般で成功するわけではない。",
            "Δ の support 上で s_ℓ を 0 にできるため、最上層のノルム検査 β0 を回避している。",
            "toy の random.Random を使った実験で、暗号学的乱数ではない。",
            "MNO26 の論文パラメータ・実装パラメータへの攻撃ではない。",
        ],
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_nonzero_collision",
        description="MNO26 commitment の非ゼロ t に対する短い Δ 衝突の検査",
    )
    ap.add_argument("--source-result", required=True,
                    help="既存の kernel_attack 結果 JSON（Δ とパラメータを読む）")
    ap.add_argument("--setup-seed", type=int, default=0)
    ap.add_argument("--witness-seed", type=int, default=7)
    ap.add_argument("--random-attempts", type=int, default=8)
    ap.add_argument("--checker", choices=("dense", "blockwise"), default="blockwise")
    ap.add_argument("--point", type=int, default=None,
                    help="same-u を確認する評価点（省略時は差の多項式の根）")
    ap.add_argument("--root-seed", type=int, default=0)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    source = json.loads(Path(a.source_result).read_text())
    if not source.get("found"):
        raise SystemExit("source result に Δ がない")
    d = source["params"]
    p = Params(q=d["q"], n=d["n"], r=d["r"], kappa=d["kappa"], tau=d["tau"],
               ell=d["ell"], delta=d["delta"], beta=d.get("beta"),
               gadget_layout=d.get("gadget_layout", "block"))
    if not is_prime(p.q):
        raise SystemExit(f"q={p.q} は素数でない")
    delta = source["claim"]["delta"]
    result = run_nonzero_commitment_attack(
        p, delta, setup_seed=a.setup_seed, witness_seed=a.witness_seed,
        random_attempts=a.random_attempts, checker=a.checker,
        point=a.point, root_seed=a.root_seed)
    result["source_result"] = str(a.source_result)
    result["source_claim"] = {
        "delta_norm": max(abs(x) for x in delta),
        "search_trials": (source.get("search") or {}).get("trials"),
    }
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "source result の Δ を読み、新しい kernel 探索は行わない。",
    }
    print(json.dumps({
        "status": result["status"],
        "t": result["crafted"]["t"],
        "t_nonzero": result["crafted"]["t_nonzero"],
        "top_norm_before": result["crafted"]["top_norm_before"],
        "top_norm_after": result["crafted"]["top_norm_after"],
        "support_overlap": result["crafted"]["support_overlap"],
        "binding_broken": result["crafted"]["judge"]["binding_broken"],
        "same_u": result["same_u"],
        "point": result["point"],
        "random_successes": result["random_honest"]["successes"],
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
