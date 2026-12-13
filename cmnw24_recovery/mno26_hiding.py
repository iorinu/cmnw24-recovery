"""MNO26 の hiding 主張を、公開 chapter の範囲で監査する。

MNO26 の abstract は「statistically hiding な PCS」を主張している。しかし、
手元の chapter で具体的に定義されている §4.1 の CMNW commitment は

    t = (I_κ ⊗ A) · s_0

で、乱数を含まない。同じ f には常に同じ t が付くため、この実装をそのまま使うと
hiding ではない。full version の randomized hiding variant は未入手であり、この
モジュールはそれを攻撃したものではない。

ここで検査するのは次の 2 点だけ:

1. §4.1 commitment の決定的性。攻撃者が f_0 ≠ f_1 を選び、challenger が
   f_b の commitment t_b を返したとき、t_0 ≠ t_1 なら t を見ただけで b を当てられる。
2. base interactive protocol の first message。`run_session` の y_0 は witness の
   s_0 そのものである。これは MNO26 が ZK 化する前の base protocol の漏洩であり、
   chapter の ZK/masking variant の反例ではない。

数値は toy の `random.Random` による再現用であり、暗号学的乱数ではない。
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
from .params import Params
from .scheme import (
    Statement,
    Witness,
    commit,
    evaluate,
    random_challenge,
    run_session,
    univariate_points,
    verify,
)


def _params_dict(p: Params) -> dict:
    return {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "tau": p.tau,
            "ell": p.ell, "delta": p.delta, "beta": p.beta,
            "alpha": p.alpha, "L": p.L, "beta0": p.beta0}


def _unit_message(p: Params, index: int) -> list[int]:
    f = [0] * p.L
    f[index] = 1
    return f


def find_distinguishing_pair(p: Params, A, message_seed: int = 0,
                             max_candidates: int = 16):
    """commitment が異なる 2 つの valid message を探す。

    まず f_0 = 0 と f_1 = e_i を試す。すべて t が衝突する場合は、再現用の
    random.Random(message_seed) で f_1 を引き直す。見つからなければ None。
    """
    f0 = [0] * p.L
    t0, _ = commit(p, A, f0)
    for i in range(min(max_candidates, p.L)):
        f1 = _unit_message(p, i)
        t1, _ = commit(p, A, f1)
        if t0 != t1:
            return {
                "f0_kind": "zero",
                "f1_kind": f"unit:{i}",
                "f1_index": i,
                "t0": t0,
                "t1": t1,
            }
    rng = random.Random(message_seed)
    for _ in range(max_candidates):
        f1 = [rng.randrange(min(p.delta, p.q)) for _ in range(p.L)]
        if f1 == f0:
            continue
        t1, _ = commit(p, A, f1)
        if t0 != t1:
            return {
                "f0_kind": "zero",
                "f1_kind": "random",
                "f1_seed": message_seed,
                "t0": t0,
                "t1": t1,
            }
    return None


def determinism_audit(p: Params, A, max_candidates: int = 16) -> dict:
    """commit の再現性と、valid message 間の commitment 衝突を数える。

    決定的な commitment では、同じ f の t は常に一致する。異なる valid f の
    t が異なれば、t を見ただけで f を識別できる。ここでは zero と unit vector
    の範囲で、その直接的な証拠を記録する。
    """
    f0 = [0] * p.L
    t0, _ = commit(p, A, f0)
    t0_repeat, _ = commit(p, A, f0)
    candidates = min(max_candidates, p.L)
    unit_commitments = []
    for i in range(candidates):
        t, _ = commit(p, A, _unit_message(p, i))
        unit_commitments.append({
            "index": i,
            "t": t,
            "equals_zero": t == t0,
        })
    distinct = {tuple(t0)}
    for item in unit_commitments:
        distinct.add(tuple(item["t"]))
    zero_collisions = [item["index"] for item in unit_commitments
                       if item["t"] == t0]
    return {
        "commit_repeatable": t0_repeat == t0,
        "candidates": candidates,
        "distinct_commitments": len(distinct),
        "zero_collisions": zero_collisions,
        "distinguishing_pair_found": len(distinct) >= 2,
        "t0": t0,
        "unit_commitments": unit_commitments,
    }


def commitment_hiding_game(p: Params, A, pair: dict) -> dict:
    """決定的 commitment に対する hiding game。

    challenger は b ← {0,1} を選び、f_b の commitment を返す。攻撃者は
    t を t_0 / t_1 と比較して b を当てる。t_0 ≠ t_1 なら 2 回とも当たる。
    """
    t0, t1 = pair["t0"], pair["t1"]
    wins = 0
    guesses = []
    for b in (0, 1):
        t = t0 if b == 0 else t1
        guess = 0 if t == t0 else 1
        guesses.append({"b": b, "guess": guess, "correct": guess == b})
        wins += int(guess == b)
    win_rate = wins / 2
    return {
        "distinguishing": t0 != t1,
        "wins": wins,
        "trials": 2,
        "win_rate": win_rate,
        "advantage": abs(win_rate - 0.5) * 2,
        "guesses": guesses,
        "t_equal": t0 == t1,
    }


def first_message_leak(p: Params, A, f: list[int], session_seed: int = 0,
                       x: int = 12345) -> dict:
    """base protocol の first message y_0 と witness の s_0 を比較する。"""
    t, s = commit(p, A, f)
    X = univariate_points(p, x % p.q)
    u = evaluate(p, X, f)
    stmt = Statement(A=A, t=t, X=X, u=u)
    rng = random.Random(session_seed)
    tr = run_session(p, stmt, Witness(s=s, f=f),
                     lambda _i: random_challenge(p, rng))
    accepted, reason = verify(p, stmt, tr)
    s0 = list(s[0])
    y0 = list(tr.y[0])
    return {
        "y0_equals_s0": y0 == s0,
        "recovered_s0": y0 if y0 == s0 else None,
        "s0_norm": max((abs(v) for v in s0), default=0),
        "y0_norm": max((abs(v) for v in y0), default=0),
        "accepted": accepted,
        "reason": reason,
        "note": ("y_0 = s_0 は base protocol の漏洩。MNO26 の ZK/masking variant を"
                 "検査したものではない。"),
    }


def run_hiding_audit(p: Params, setup_seed: int = 0, message_seed: int = 0,
                     session_seed: int = 0, max_candidates: int = 16) -> dict:
    setup = B.random_setup(p, setup_seed)
    A = setup.A_list()
    determinism = determinism_audit(p, A, max_candidates)
    pair = find_distinguishing_pair(p, A, message_seed, max_candidates)
    if pair is None:
        commitment_game = {
            "distinguishing": False,
            "wins": None,
            "trials": 0,
            "win_rate": None,
            "advantage": None,
            "guesses": [],
            "t_equal": True,
        }
        status = "no_distinguishing_pair"
    else:
        commitment_game = commitment_hiding_game(p, A, pair)
        status = "commitment_distinguished" if commitment_game["distinguishing"] else "not_observed"

    f = [0] * p.L
    if pair is not None and "f1_index" in pair:
        f = _unit_message(p, pair["f1_index"])
    else:
        f[0] = 1
    leak = first_message_leak(p, A, f, session_seed)
    hiding_impossible = (determinism["commit_repeatable"]
                         and determinism["distinguishing_pair_found"])
    return {
        "status": status,
        "hiding_impossible_if_deterministic": hiding_impossible,
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "params": _params_dict(p),
        "setup": {"kind": setup.kind, "seed": setup.seed},
        "commitment": {
            "scheme": "MNO26 §4.1 / CMNW commitment",
            "formula": "t = (I_kappa ⊗ A) · s_0",
            "randomized": False,
            "pair": pair,
            "game": commitment_game,
            "determinism": determinism,
        },
        "first_message": leak,
        "scope": ("chapter §4.1 の決定的 commitment と base interactive protocol の監査。"
                  "full version の randomized hiding variant / ZK wrapper は実装・検証していない。"),
        "caveats": [
            "MNO26 の abstract は statistically hiding PCS を主張している。",
            "chapter で具体化された §4.1 commitment は乱数を含まず、そのままでは hiding でない。",
            "full version の hiding variant は未入手であり、この結果はその variant の反例ではない。",
            "first message の漏洩は ZK 化前の base protocol についての観測である。",
            "random.Random は再現用で、暗号学的乱数ではない。",
            "決定的 commitment で異なる valid message の t が異なるなら、hiding は成立しない。",
        ],
    }


def preset_params() -> Params:
    return Params(q=67_108_859, n=1, r=32, kappa=1, tau=1,
                  ell=2, delta=2, beta=1)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_hiding",
        description="MNO26 §4.1 commitment と base protocol の hiding 監査",
    )
    ap.add_argument("--q", type=int, default=67_108_859)
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--r", type=int, default=32)
    ap.add_argument("--kappa", type=int, default=1)
    ap.add_argument("--tau", type=int, default=1)
    ap.add_argument("--ell", type=int, default=2)
    ap.add_argument("--delta", type=int, default=2)
    ap.add_argument("--beta", type=int, default=1)
    ap.add_argument("--setup-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--session-seed", type=int, default=0)
    ap.add_argument("--max-candidates", type=int, default=16)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    if not is_prime(a.q):
        raise SystemExit(f"q={a.q} は素数でない")
    if min(a.n, a.r, a.kappa, a.tau, a.delta) < 1 or a.r < 2 or a.delta < 2 or a.ell < 0:
        raise SystemExit("r ≥ 2, δ ≥ 2, n・κ・τ ≥ 1, ℓ ≥ 0 が必要")
    p = Params(q=a.q, n=a.n, r=a.r, kappa=a.kappa, tau=a.tau,
               ell=a.ell, delta=a.delta, beta=a.beta)
    result = run_hiding_audit(p, a.setup_seed, a.message_seed,
                              a.session_seed, a.max_candidates)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "決定的 commitment と base protocol の監査。乱数は再現用 random.Random。",
    }
    print(json.dumps({
        "status": result["status"],
        "q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "ell": p.ell,
        "L": p.L,
        "distinguishing": result["commitment"]["game"]["distinguishing"],
        "advantage": result["commitment"]["game"]["advantage"],
        "hiding_impossible_if_deterministic": result["hiding_impossible_if_deterministic"],
        "y0_equals_s0": result["first_message"]["y0_equals_s0"],
        "accepted": result["first_message"]["accepted"],
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
