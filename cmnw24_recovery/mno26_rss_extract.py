"""MNO26 の RSS 抽出器（Lemma 14/15）の toy 数値監査。

5r 個の binary challenge を横に並べた `C = [C_1 | ... | C_{5r}]` に対し、
整数右逆元 `H` を HNF で計算し、Lemma 14 の
`s_j = (H ⊗ I) · [s_{j-1,1}; ...; s_{j-1,5r}]`
を小さなパラメータで実行する。

ただし、実際の CWSS tree を構成して transcript から抽出するのではなく、
次の層の witness を各層のノルム上限でランダムに生成する。したがって本モジュールが
測るのは「HNF 右逆元の実際の係数」と「抽出式のノルム増幅」であり、RSS の成功確率や
論文パラメータの安全性ではない。詳細は docs/mno26-attack-plan.md の A3 を参照。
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
from .field import is_prime
from .mno26_audit import hnf_log2_estimate
from .params import Params


def _egcd(a: int, b: int) -> tuple[int, int, int]:
    """`g = s*a + t*b`、`g >= 0` を返す。"""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def _det_int(matrix: list[list[int]]) -> int:
    """Bareiss 法による整数行列の行列式（小さい行列専用）。"""
    n = len(matrix)
    if n == 0:
        return 1
    if n == 1:
        return matrix[0][0]
    a = [row[:] for row in matrix]
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            for i in range(k + 1, n):
                if a[i][k] != 0:
                    a[k], a[i] = a[i], a[k]
                    sign = -sign
                    break
            else:
                return 0
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * pivot - a[i][k] * a[k][j]) // prev
        prev = pivot
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[-1][-1]


def _adjugate(matrix: list[list[int]]) -> list[list[int]]:
    """余因子行列（`adj(A) A = det(A) I`）。"""
    n = len(matrix)
    if n == 1:
        return [[1]]
    out = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            minor = [[matrix[r][c] for c in range(n) if c != i]
                     for r in range(n) if r != j]
            out[i][j] = ((-1) ** (i + j)) * _det_int(minor)
    return out


def _matmul(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    return [[sum(a[i][k] * b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))] for i in range(len(a))]


def hnf_right_inverse(matrix: list[list[int]]) -> list[list[int]] | None:
    """`A B = I` を満たす整数右逆元 B を HNF で返す。存在しなければ None。

    列基本変形で `A K = [U | *]`、`det(U) = ±1` を作り、
    `B = K_1 U^{-1}` を返す。`A` はフルランクな整数行列を想定する。
    """
    n = len(matrix)
    if n == 0:
        return []
    m = len(matrix[0])
    if m < n or any(len(row) != m for row in matrix):
        return None
    a = [row[:] for row in matrix]
    k = [[1 if i == j else 0 for j in range(m)] for i in range(m)]

    for i in range(n):
        pivot_col = next((j for j in range(i, m) if a[i][j] != 0), None)
        if pivot_col is None:
            return None
        if pivot_col != i:
            for r in range(n):
                a[r][i], a[r][pivot_col] = a[r][pivot_col], a[r][i]
            for r in range(m):
                k[r][i], k[r][pivot_col] = k[r][pivot_col], k[r][i]

        for j in range(i + 1, m):
            x, y = a[i][i], a[i][j]
            if y == 0:
                continue
            g, s, t = _egcd(x, y)
            old_i = [a[r][i] for r in range(n)]
            old_j = [a[r][j] for r in range(n)]
            old_ki = [k[r][i] for r in range(m)]
            old_kj = [k[r][j] for r in range(m)]
            for r in range(n):
                a[r][i] = s * old_i[r] + t * old_j[r]
                a[r][j] = (-y // g) * old_i[r] + (x // g) * old_j[r]
            for r in range(m):
                k[r][i] = s * old_ki[r] + t * old_kj[r]
                k[r][j] = (-y // g) * old_ki[r] + (x // g) * old_kj[r]

        if a[i][i] < 0:
            for r in range(n):
                a[r][i] = -a[r][i]
            for r in range(m):
                k[r][i] = -k[r][i]

    u = [row[:n] for row in a[:n]]
    det_u = _det_int(u)
    if abs(det_u) != 1:
        return None
    adj = _adjugate(u)
    u_inv = [[det_u * adj[i][j] for j in range(n)] for i in range(n)]
    k1 = [[k[r][c] for c in range(n)] for r in range(m)]
    b = _matmul(k1, u_inv)
    ident = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    if _matmul(matrix, b) != ident:
        return None
    return b


def _apply_h_kron(h: list[list[int]], inputs: list[list[int]],
                  p: Params, layer: int) -> list[int]:
    """`(H ⊗ I_{r^layer n α})` を 5r 個の入力に適用する。"""
    if len(h) != 5 * p.r * p.kappa or any(len(row) != p.r * p.kappa for row in h):
        raise ValueError("H の形が (5rκ) × (rκ) でない")
    base = (p.r ** layer) * p.n * p.alpha
    blocks: list[list[int]] = []
    for vec in inputs:
        if len(vec) != p.kappa * base:
            raise ValueError("入力ベクトルの長さが κ·r^layer·n·α と一致しない")
        for t in range(p.kappa):
            blocks.append(vec[t * base:(t + 1) * base])
    if len(blocks) != 5 * p.r * p.kappa:
        raise ValueError("入力のブロック数が 5rκ と一致しない")
    out_blocks: list[list[int]] = []
    for a in range(p.r * p.kappa):
        acc = [0] * base
        for b in range(5 * p.r * p.kappa):
            coef = h[b][a]  # H は (5rκ) × (rκ)
            if coef:
                blk = blocks[b]
                for i, x in enumerate(blk):
                    acc[i] += coef * x
        out_blocks.append(acc)
    out: list[int] = []
    for blk in out_blocks:
        out.extend(blk)
    return out


def _hnf_trials(p: Params, trials: int, seed: int) -> tuple[dict, list[list[int]]]:
    rng = random.Random(seed)
    norms = []
    bit_lengths = []
    attempts = 0
    first_h = None
    for _ in range(trials):
        for _ in range(100):
            attempts += 1
            a = [[rng.randrange(2) for _ in range(5 * p.r * p.kappa)]
                 for _ in range(p.r * p.kappa)]
            h = hnf_right_inverse(a)
            if h is not None:
                if first_h is None:
                    first_h = h
                flat = [abs(x) for row in h for x in row]
                norms.append(max(flat, default=0))
                bit_lengths.append(max(1, max(flat, default=0)).bit_length())
                break
        else:
            raise RuntimeError("100 回試行しても右逆元を持つ challenge が見つからない")
    if first_h is None:
        raise RuntimeError("H を得られなかった")
    summary = {
        "trials": trials,
        "challenge_attempts": attempts,
        "max_abs_by_trial": norms,
        "mean_max_abs": sum(norms) / len(norms),
        "max_abs": max(norms),
        "max_bit_length": max(bit_lengths),
        "hnf_log2_estimate": round(hnf_log2_estimate(p), 3),
    }
    return summary, first_h


def _extract_trials(p: Params, h: list[list[int]], trials: int, seed: int) -> dict:
    rng = random.Random(seed)
    all_norms = []
    for _ in range(trials):
        bound = p.beta0
        norms = []
        for layer in range(1, p.ell + 1):
            inputs = [[rng.randint(-bound, bound) for _ in range(p.s_len(layer - 1))]
                      for _ in range(5 * p.r)]
            out = _apply_h_kron(h, inputs, p, layer)
            bound = max((abs(x) for x in out), default=0)
            norms.append(bound)
        all_norms.append(norms)
    by_layer = [max(row[j] for row in all_norms) for j in range(p.ell)]
    return {
        "trials": trials,
        "max_norm_by_layer": by_layer,
        "log2_max_norm_by_layer": [round(math.log2(x), 3) if x else None
                                   for x in by_layer],
    }


def run_rss_audit(p: Params, hnf_trials: int = 5, extract_trials: int = 5,
                  seed: int = 12345) -> dict:
    if p.ell < 1:
        raise ValueError("ℓ ≥ 1 が必要")
    if hnf_trials < 1 or extract_trials < 1:
        raise ValueError("trial 数は 1 以上が必要")
    hnf, h = _hnf_trials(p, hnf_trials, seed)
    extraction = _extract_trials(p, h, extract_trials, seed + 1)
    layers = list(range(1, p.ell + 1))
    heuristic = [round(_beta_star_layers(p, j), 3) for j in layers]
    actual = extraction["log2_max_norm_by_layer"]
    return {
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "params": {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa,
                   "tau": p.tau, "ell": p.ell, "delta": p.delta,
                   "beta": p.beta, "alpha": p.alpha, "L": p.L,
                   "beta0": p.beta0},
        "scope": ("Lemma 14 の HNF 右逆元と抽出式を toy で実行し、実際の H の係数と"
                  "ノルム増幅を測る。実際の CWSS tree / transcript からの抽出ではない。"),
        "hnf": hnf,
        "extraction": extraction,
        "beta_star": {
            "heuristic_log2_by_layer": heuristic,
            "actual_log2_by_layer": actual,
            "actual_minus_heuristic": [
                None if a is None else round(a - b, 3)
                for a, b in zip(actual, heuristic)
            ],
        },
        "caveats": [
            "次の層の witness は各層のノルム上限で一様ランダムに生成した合成データであり、実際の transcript ではない。",
            "したがって RSS の成功確率、CWSS tree の構成、抽出器全体の完全性は検証していない。",
            "HNF 右逆元は実際の random binary challenge に対して計算したが、 toy の小さい r, κ のみ。",
            "β_l* の Big-O 定数は論文にないため、heuristic は定数 1 の比較値にすぎない。",
            "論文パラメータ・実装パラメータの攻撃ではない。",
        ],
    }


def _beta_star_layers(p: Params, layers: int) -> float:
    m = 5 * p.r * p.kappa
    per_layer = math.log2(m) + hnf_log2_estimate(p)
    return layers * per_layer + math.log2(p.beta0)


def preset_params() -> dict[str, Params]:
    return {
        "toy_r2_k1_l2": Params(q=67_108_859, n=1, r=2, kappa=1, tau=1,
                               ell=2, delta=2, beta=1),
        "toy_r2_k1_l3": Params(q=67_108_859, n=1, r=2, kappa=1, tau=1,
                               ell=3, delta=2, beta=1),
        "toy_r4_k2_l2": Params(q=67_108_859, n=1, r=4, kappa=2, tau=1,
                               ell=2, delta=2, beta=1),
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_rss_extract",
        description="MNO26 RSS の HNF 右逆元・抽出ノルム toy 監査",
    )
    ap.add_argument("--hnf-trials", type=int, default=5)
    ap.add_argument("--extract-trials", type=int, default=5)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    rows = {}
    for name, p in preset_params().items():
        if not is_prime(p.q):
            raise SystemExit(f"q={p.q} は素数でない")
        rows[name] = run_rss_audit(p, a.hnf_trials, a.extract_trials, a.seed)
    result = {
        "status": "ok",
        "rows": rows,
        "run_info": {
            "argv": list(sys.argv[1:] if argv is None else argv),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "wall_seconds": time.perf_counter() - t0,
            "note": ("HNF と抽出式の toy 監査。次層 witness は合成。"
                     "実際の transcript からの抽出ではない。"),
        },
    }
    print(json.dumps({
        name: {
            "hnf_max_abs": row["hnf"]["max_abs"],
            "hnf_bits": row["hnf"]["max_bit_length"],
            "actual_log2": row["beta_star"]["actual_log2_by_layer"],
            "heuristic_log2": row["beta_star"]["heuristic_log2_by_layer"],
        }
        for name, row in rows.items()
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
