"""MNO26/CMNW の同じ評価点・同じ評価値に対する 2 opening の toy 実験。

既存のゼロコミットメント攻撃（`kernel_attack.py`）は同じ `t=0` を開く 2 つの
opening を作る。ここでは追加で、評価多項式の差 `F' = f_1 - f_0` が選んだ点 `z`
で 0 になるようにし、同じ `(X(z), u)` に対して 2 つの opening が受理されることを
確かめる。`n=κ=τ=1` のとき `evaluate` は普通の多項式評価なので、`F'` の根は
有限体上の多項式の根として求められる。

これは toy の `t=0` 攻撃の延長であり、論文パラメータの evaluation binding を
破ったという主張ではない。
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
from .kernel_attack import construct_zero_commitment_openings
from .params import Params
from .scheme import Statement, evaluate, univariate_points


def trim(coeffs, q: int) -> list[int]:
    """係数を mod q にし、末尾の 0 を落とす。空 list は零多項式。"""
    out = [int(x) % q for x in coeffs]
    while out and out[-1] == 0:
        out.pop()
    return out


def eval_poly(coeffs: list[int], x: int, q: int) -> int:
    """Horner 法で多項式を評価する（係数は低次から高次）。"""
    acc = 0
    for c in reversed(coeffs):
        acc = (acc * x + c) % q
    return acc


def _add(a: list[int], b: list[int], q: int) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % q
    return trim(out, q)


def _sub(a: list[int], b: list[int], q: int) -> list[int]:
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % q
    return trim(out, q)


def _mul(a: list[int], b: list[int], q: int) -> list[int]:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % q
    return trim(out, q)


def _divmod(a: list[int], b: list[int], q: int) -> tuple[list[int], list[int]]:
    """多項式の除算。b は非零。"""
    a = trim(a, q)
    b = trim(b, q)
    if not b:
        raise ZeroDivisionError("多項式のゼロ除算")
    if len(a) < len(b):
        return [], a
    inv_lc = pow(b[-1], -1, q)
    rem = a[:]
    quo = [0] * (len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        coef = rem[i + len(b) - 1] * inv_lc % q
        if coef:
            quo[i] = coef
            for j, bj in enumerate(b):
                rem[i + j] = (rem[i + j] - coef * bj) % q
    return trim(quo, q), trim(rem, q)


def _mod(a: list[int], b: list[int], q: int) -> list[int]:
    return _divmod(a, b, q)[1]


def _monic(a: list[int], q: int) -> list[int]:
    a = trim(a, q)
    if not a:
        return []
    inv = pow(a[-1], -1, q)
    return [(x * inv) % q for x in a]


def _gcd(a: list[int], b: list[int], q: int) -> list[int]:
    a, b = trim(a, q), trim(b, q)
    while b:
        a, b = b, _mod(a, b, q)
    return _monic(a, q)


def _pow_mod(base: list[int], exp: int, mod: list[int], q: int) -> list[int]:
    """base^exp mod `mod` をバイナリ法で計算する。"""
    result = [1]
    base = _mod(base, mod, q)
    while exp:
        if exp & 1:
            result = _mod(_mul(result, base, q), mod, q)
        base = _mod(_mul(base, base, q), mod, q)
        exp >>= 1
    return result


def _split_roots(g: list[int], q: int, rng: random.Random) -> list[int]:
    """Cantor–Zassenhaus で、一次因子だけからなる g の根を求める。"""
    g = _monic(g, q)
    deg = len(g) - 1
    if deg <= 0:
        return []
    if deg == 1:
        return [(-g[0] * pow(g[1], -1, q)) % q]
    if q == 2:
        return [x for x in (0, 1) if eval_poly(g, x, q) == 0]
    exp = (q - 1) // 2
    for _ in range(200):
        a = rng.randrange(q)
        # gcd(g, (x+a)^((q-1)/2) - 1) で根を半分に分ける
        h = _sub(_pow_mod([a, 1], exp, g, q), [1], q)
        d = _gcd(g, h, q)
        if 0 < len(d) - 1 < deg:
            qq, rr = _divmod(g, d, q)
            if rr:
                raise ArithmeticError("多項式除算の余りが 0 でない")
            return _split_roots(d, q, rng) + _split_roots(qq, q, rng)
    # 極端に小さい体では総当たりに落とす（通常はここに来ない）
    if q <= 100_000:
        return [x for x in range(q) if eval_poly(g, x, q) == 0]
    raise RuntimeError("多項式の根分割に失敗")


def roots_mod_prime(coeffs: list[int], q: int, seed: int = 0) -> list[int]:
    """有限体 F_q 上の多項式の根をすべて返す（重複なし）。

    零多項式は「すべての点が根」なので、この関数では例外にする。
    `gcd(f, x^q - x)` で F_q 内の一次因子だけを取り出してから分割する。
    """
    f = trim(coeffs, q)
    if not f:
        raise ValueError("零多項式はすべての点を根にする")
    if len(f) == 1:
        return []
    if len(f) == 2:
        return [(-f[0] * pow(f[1], -1, q)) % q]
    xq = _pow_mod([0, 1], q, f, q)
    h = _sub(xq, [0, 1], q)
    g = _gcd(f, h, q)
    if len(g) <= 1:
        return []
    roots = sorted(set(_split_roots(g, q, random.Random(seed))))
    for z in roots:
        if eval_poly(f, z, q) != 0:
            raise ArithmeticError("根の検算に失敗")
    return roots


def polynomial_coefficients(p: Params, f: list[int]) -> list[int]:
    """`n=κ=τ=1` のときの `evaluate` を普通の多項式の係数として返す。

    `evaluate` は X_j = x^{r^j m} を順に掛けるので、f の添字 i は
    x^i の係数になる（i の r 進展開の桁が各 X_j の指数に対応する）。
    """
    if p.tau != 1 or p.kappa != 1 or p.n != 1:
        raise ValueError("この多項式表現は n=κ=τ=1 専用")
    return trim(f, p.q)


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


def run_same_u_attack(p: Params, delta: list[int], setup_seed: int = 0,
                      eval_seed: int = 0, root_seed: int = 0,
                      point: int | None = None, checker: str = "blockwise") -> dict:
    """同じ `t`・同じ評価点・同じ評価値 `u` を開く 2 opening を検査する。"""
    if p.tau != 1 or p.kappa != 1 or p.n != 1:
        raise ValueError("同じ評価値の実験は n=κ=τ=1 専用")
    setup = B.random_setup(p, setup_seed)
    A = setup.A_list()
    op0, op1 = construct_zero_commitment_openings(p, A, delta)
    coeffs = polynomial_coefficients(p, list(op1.f))
    if not coeffs:
        return {"status": "zero_polynomial", "found": False,
                "note": "差の多項式が零多項式。すべての点で同じ評価値になる。"}
    roots = roots_mod_prime(coeffs, p.q, root_seed)
    nonzero_roots = [z for z in roots if z % p.q != 0]
    if point is not None:
        z = point % p.q
        if eval_poly(coeffs, z, p.q) != 0:
            return {"status": "point_not_a_root", "found": False, "point": z,
                    "roots": roots}
    elif nonzero_roots:
        z = nonzero_roots[0]
    elif roots:
        z = roots[0]
    else:
        return {"status": "no_evaluation_root", "found": False, "roots": roots,
                "note": "差の多項式は F_q に根を持たない。別の Δ が必要。"}
    X = univariate_points(p, z)
    u0 = evaluate(p, X, list(op0.f))
    u1 = evaluate(p, X, list(op1.f))
    judged = B.judge_binding(p, setup, [0], op0, op1, checker=checker)
    runs = []
    for op, u in ((op0, u0), (op1, u1)):
        stmt = Statement(A=A, t=[0], X=X, u=u)
        runs.append(B.run_interactive(p, stmt, B.HonestProver(p, stmt, op.witness()),
                                      random.Random(eval_seed)))
    same_u = u0 == u1
    accepted = [r["accepted"] for r in runs]
    found = bool(judged.get("binding_broken") and same_u and all(accepted))
    tr0, tr1 = runs[0]["transcript"], runs[1]["transcript"]
    same_first_message = tr0.y[0] == tr1.y[0] and tr0.v[0] == tr1.v[0]
    same_challenges = tr0.C == tr1.C
    responses_differ = any(
        tr0.y[i] != tr1.y[i] or tr0.v[i] != tr1.v[i]
        for i in range(1, len(tr0.y))
    )
    # 同じ first message・同じ challenge 列・異なる response が両方受理されるなら、
    # toy の RUR 抽出ゲームに対する反例イベントになる。
    rur_event = bool(same_first_message and same_challenges and
                     responses_differ and all(accepted))
    return {
        "status": "same_u_both_accepted" if found else "not_observed",
        "found": found,
        "t": [0],
        "point": z,
        "u": [u0, u1],
        "same_u": same_u,
        "same_first_message": same_first_message,
        "same_challenges": same_challenges,
        "responses_differ": responses_differ,
        "rur_event": rur_event,
        "f_distinct_mod_q": [x % p.q for x in op0.f] != [x % p.q for x in op1.f],
        "roots": roots,
        "nonzero_roots": nonzero_roots,
        "degree": len(coeffs) - 1,
        "nonzero_coefficients": len([x for x in coeffs if x]),
        "judge": _judge_summary(judged),
        "accepted": accepted,
        "reasons": [r["reason"] for r in runs],
        "challenges_issued": [r["challenges_issued"] for r in runs],
        "setup": {"kind": setup.kind, "seed": setup.seed},
        "caveats": [
            "toy の t=0 ゼロコミットメント攻撃の延長であり、論文パラメータの破りではない。",
            "同じ t を開く 2 opening が既に存在するため、evaluation binding は commitment binding の破れに従属する。",
            "RUR event も同じ toy binding 反例の帰結であり、MNO26 の RUR 定理全体の反例ではない。",
            "MNO26 の ZK/Fischlin wrapper は実装していない。",
        ],
    }


def _params_from_source(source: dict) -> Params:
    d = source["params"]
    return Params(q=d["q"], n=d["n"], r=d["r"], kappa=d["kappa"], tau=d["tau"],
                  ell=d["ell"], delta=d["delta"], beta=d.get("beta"),
                  gadget_layout=d.get("gadget_layout", "block"))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_eval_collision",
        description="同じ t・同じ評価点・同じ u を開く toy 2 opening の検査",
    )
    ap.add_argument("--source-result", required=True,
                    help="既存の kernel_attack 結果 JSON（Δ とパラメータを読む）")
    ap.add_argument("--setup-seed", type=int, default=0)
    ap.add_argument("--eval-seed", type=int, default=0)
    ap.add_argument("--root-seed", type=int, default=0)
    ap.add_argument("--point", type=int, help="根を指定する（省略時は最初の非零根）")
    ap.add_argument("--checker", choices=("dense", "blockwise"), default="blockwise")
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    source = json.loads(Path(a.source_result).read_text())
    if not source.get("found"):
        raise SystemExit("source result に Δ がない")
    p = _params_from_source(source)
    delta = source["claim"]["delta"]
    result = run_same_u_attack(p, delta, setup_seed=a.setup_seed,
                               eval_seed=a.eval_seed, root_seed=a.root_seed,
                               point=a.point, checker=a.checker)
    result["source_result"] = str(a.source_result)
    result["source_claim"] = {
        "delta": list(delta),
        "delta_norm": max(abs(x) for x in delta),
        "search_trials": (source.get("search") or {}).get("trials"),
    }
    result["scope"] = ("toy の t=0 ゼロコミットメント攻撃に対する same-u 検査。"
                       "論文パラメータの evaluation binding 破りではない。")
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "source result の Δ を読み、新しい kernel 探索は行わない。",
    }
    print(json.dumps({k: result.get(k) for k in
                      ("status", "found", "point", "u", "same_u",
                       "f_distinct_mod_q", "roots", "judge", "accepted")},
                     ensure_ascii=False, indent=1, default=str))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
