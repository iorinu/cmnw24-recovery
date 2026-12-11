"""CMNW24/MNO26 commitment のゼロコミットメント型 binding 反例。

`A Δ ≡ 0 (mod q)`、`G Δ ≢ 0 (mod q)`、`‖Δ‖∞ ≤ β` を満たす `Δ` から、
`t = 0` に対する 2 つの有効 opening を作る。MNO26 は §4.1 で CMNW24 の
Setup/Commit/Open をそのまま使うため、この構成は MNO26 の commitment にも適用できる。

詳細と限界は docs/binding-kernel-attack.md を参照。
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
from .params import Params
from .scheme import Statement, evaluate, univariate_points


def params_dict(p: Params) -> dict:
    return {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "tau": p.tau,
            "ell": p.ell, "delta": p.delta, "beta": p.beta, "alpha": p.alpha,
            "L": p.L, "beta0": p.beta0, "gadget_layout": p.gadget_layout}


def construct_zero_commitment_openings(p: Params, A, delta) -> tuple[B.Opening, B.Opening]:
    """Δ から、同じ t=0 を開く 2 つの opening を作る。"""
    m = p.dims()["A"][1]
    if len(delta) != m:
        raise ValueError(f"Δ の長さが {m} でない")
    if any(not isinstance(x, int) or isinstance(x, bool) for x in delta):
        raise ValueError("Δ は整数の列でなければならない")
    if max((abs(x) for x in delta), default=0) > p.beta0:
        raise ValueError("‖Δ‖∞ が β を超えている")
    if not any(delta):
        raise ValueError("Δ がゼロ")
    if any(sum(int(a) * int(x) for a, x in zip(row, delta)) % p.q for row in A):
        raise ValueError("A Δ ≠ 0 (mod q)")

    f1 = gadget(list(delta), p.n, p.alpha, p.delta, p.q, p.gadget_layout)
    if not any(x % p.q for x in f1):
        raise ValueError("G Δ = 0 (mod q)")
    f1 = f1 + [0] * (p.L - len(f1))

    s0 = [[0] * p.s_len(j) for j in range(p.ell + 1)]
    s1 = [[0] * p.s_len(j) for j in range(p.ell + 1)]
    s1[p.ell][:m] = list(delta)
    return B.Opening.of([0] * p.L, s0), B.Opening.of(f1, s1)


def _pivot_inverse(row, q: int) -> int:
    if row[-1] % q == 0:
        raise ValueError("A の最後の列が mod q で可逆でない")
    return pow(row[-1] % q, -1, q)


def find_ternary_kernel_vector(p: Params, A, seed: int = 12345,
                               max_trials: int = 10_000_000) -> tuple[list[int] | None, int]:
    """n=1 の A に対し、最後の座標を解いて {-1,0,1} の kernel を探す。"""
    if p.n != 1:
        raise ValueError("この探索は n=1 専用")
    m = p.dims()["A"][1]
    row = [int(x) % p.q for x in A[0]]
    if len(row) != m:
        raise ValueError("A の形が不正")
    inv_last = _pivot_inverse(row, p.q)
    rng = random.Random(seed)
    for trial in range(1, max_trials + 1):
        delta = [rng.randrange(-1, 2) for _ in range(m - 1)]
        acc = sum(a * x for a, x in zip(row, delta)) % p.q
        last = (-acc * inv_last) % p.q
        if last == p.q - 1:
            last = -1
        elif last not in (0, 1):
            continue
        delta.append(last)
        if not any(delta):
            continue
        if any(gadget(delta, p.n, p.alpha, p.delta, p.q, p.gadget_layout)):
            return delta, trial
    return None, max_trials


def find_ternary_kernel_vector_numpy(p: Params, A, seed: int = 12345,
                                     batch: int = 200_000,
                                     max_trials: int = 10_000_000) -> tuple[list[int] | None, int]:
    """NumPy で候補をまとめて生成する。

    内積と最後の座標の計算は int64 で行う。`(m-1)q` と `q^2` が
    int64 に収まる範囲だけを扱い、それ以上は明示的に拒否する。
    """
    try:
        import numpy as np
    except ImportError as exc:  # pragma: no cover - 環境依存
        raise RuntimeError("--backend numpy には NumPy が必要") from exc
    if p.n != 1:
        raise ValueError("この探索は n=1 専用")
    m = p.dims()["A"][1]
    row = np.array([int(x) % p.q for x in A[0]], dtype=np.int64)
    if len(row) != m:
        raise ValueError("A の形が不正")
    if (m - 1) * p.q >= 2**63 or p.q * p.q >= 2**63:
        raise ValueError("この NumPy 経路は int64 の範囲を超える")
    inv_last = _pivot_inverse([int(x) for x in row], p.q)
    rng = np.random.default_rng(seed)
    tried = 0
    while tried < max_trials:
        n = min(batch, max_trials - tried)
        d = rng.integers(-1, 2, size=(n, m - 1), dtype=np.int8)
        acc = d @ row[:-1]
        last = ((-acc.astype(np.int64)) % p.q * inv_last) % p.q
        mask = (last == 0) | (last == 1) | (last == p.q - 1)
        for idx in np.flatnonzero(mask):
            delta = [int(x) for x in d[idx]]
            value = int(last[idx])
            delta.append(-1 if value == p.q - 1 else value)
            if not any(delta):
                continue
            if any(gadget(delta, p.n, p.alpha, p.delta, p.q, p.gadget_layout)):
                return delta, tried + int(idx) + 1
        tried += n
    return None, max_trials


def _search(p: Params, A, backend: str, seed: int, batch: int, max_trials: int):
    if backend == "auto":
        try:
            import numpy  # noqa: F401
        except ImportError:
            backend = "python"
        else:
            backend = "numpy"
    if backend == "numpy":
        return find_ternary_kernel_vector_numpy(p, A, seed, batch, max_trials), backend
    return find_ternary_kernel_vector(p, A, seed, max_trials), "python"


def run_kernel_attack(p: Params, setup_seed: int = 0, search_seed: int = 12345,
                      backend: str = "auto", batch: int = 200_000,
                      max_trials: int = 10_000_000, checker: str = "blockwise",
                      eval_point: int = 0, eval_seed: int = 0) -> dict:
    setup = B.random_setup(p, setup_seed)
    A = setup.A_list()
    (delta, trials), used_backend = _search(p, A, backend, search_seed, batch, max_trials)
    result = {
        "paper": {
            "label": "MNO26",
            "authors": ["Varun Maram", "Ngoc Khanh Nguyen", "George O'Rourke"],
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
            "commitment_note": "MNO26 §4.1 reuses CMNW24 §4.1 Setup/Commit/Open; binding is inherited under SIS.",
        },
        "scope": "Toy random Setup with n=1; not an MNO26/CMNW24 paper-parameter or practical-parameter break.",
        "params": params_dict(p),
        "setup": {"kind": setup.kind, "seed": setup.seed},
        "search": {"backend": used_backend, "seed": search_seed, "trials": trials,
                   "max_trials": max_trials, "batch": batch},
    }
    if delta is None:
        result.update(found=False, reason="kernel_not_found_within_max_trials")
        return result

    op0, op1 = construct_zero_commitment_openings(p, A, delta)
    judged = B.judge_binding(p, setup, [0], op0, op1, checker=checker)
    X = univariate_points(p, eval_point)
    u0 = evaluate(p, X, list(op0.f))
    u1 = evaluate(p, X, list(op1.f))
    runs = []
    for op, u in ((op0, u0), (op1, u1)):
        stmt = Statement(A=A, t=[0], X=X, u=u)
        runs.append(B.run_interactive(p, stmt, B.HonestProver(p, stmt, op.witness()),
                                      random.Random(eval_seed)))
    sis = judged.get("sis") or {}
    sis_summary = {k: sis.get(k) for k in
                   ("ok", "layer_j", "delta_norm", "bound_2beta", "delta_nonzero",
                    "kernel_ok", "G_differs", "A_block_zero", "sis_block_index")}
    judge_summary = {k: judged.get(k) for k in
                     ("setup_kind", "setup_seed", "binding_broken", "reason",
                      "f_distinct_mod_q", "open_check", "independent_check",
                      "independent_check_mode")}
    result.update({
        "found": True,
        "claim": {
            "t": [0],
            "delta": list(delta),
            "delta_norm": max(abs(x) for x in delta),
            "delta_nonzero": any(delta),
            "A_delta_zero": True,
            "G_delta_nonzero": True,
            "f1_nonzero": any(x % p.q for x in op1.f),
        },
        "judge": judge_summary,
        "sis": sis_summary,
        "evaluation": {
            "point": eval_point,
            "u": [u0, u1],
            "accepted": [r["accepted"] for r in runs],
            "reasons": [r["reason"] for r in runs],
            "challenges_issued": [r["challenges_issued"] for r in runs],
            "note": "CMNW base interactive protocol; MNO26 ZK/Fischlin wrapper is not implemented.",
        },
        "caveats": [
            "This is a toy n=1 instance; q is far below cryptographic parameters.",
            "The construction is an actual SIS solution, so at large parameters it reduces to SIS hardness.",
            "No claim is made about MNO26/CMNW24 security at paper or practical parameters.",
        ],
    })
    return result


def _params_from_args(a) -> Params:
    if not is_prime(a.q):
        sys.exit(f"q={a.q} は素数でない")
    if min(a.r, a.n, a.kappa, a.tau, a.delta) < 1 or a.r < 2 or a.delta < 2 or a.ell < 0:
        sys.exit("r ≥ 2, δ ≥ 2, n・κ・τ ≥ 1, ℓ ≥ 0 が必要")
    return Params(q=a.q, n=a.n, r=a.r, kappa=a.kappa, tau=a.tau, ell=a.ell,
                  delta=a.delta, beta=a.beta, gadget_layout=a.gadget_layout)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.kernel_attack",
        description="CMNW24/MNO26 commitment のゼロコミットメント型 binding 反例",
    )
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--r", type=int, default=2)
    ap.add_argument("--kappa", type=int, default=1)
    ap.add_argument("--tau", type=int, default=1)
    ap.add_argument("--ell", type=int, default=2)
    ap.add_argument("--delta", type=int, default=2)
    ap.add_argument("--beta", type=int, default=1)
    ap.add_argument("--gadget-layout", choices=("block", "global"), default="block")
    ap.add_argument("--setup-seed", type=int, default=0)
    ap.add_argument("--search-seed", type=int, default=12345)
    ap.add_argument("--backend", choices=("auto", "numpy", "python"), default="auto")
    ap.add_argument("--batch", type=int, default=200_000)
    ap.add_argument("--max-trials", type=int, default=10_000_000)
    ap.add_argument("--checker", choices=("dense", "blockwise"), default="blockwise")
    ap.add_argument("--eval-point", type=int, default=0)
    ap.add_argument("--eval-seed", type=int, default=0)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    p = _params_from_args(a)
    t0 = time.perf_counter()
    result = run_kernel_attack(p, setup_seed=a.setup_seed, search_seed=a.search_seed,
                               backend=a.backend, batch=a.batch, max_trials=a.max_trials,
                               checker=a.checker, eval_point=a.eval_point, eval_seed=a.eval_seed)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "random.Random and NumPy PCG64 are used for reproducibility, not cryptography.",
    }
    print(json.dumps({k: result.get(k) for k in ("found", "search", "judge", "evaluation")},
                     ensure_ascii=False, indent=1, default=str))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
