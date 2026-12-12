"""MNO26 RSS の HNF 右逆元の係数サイズ・成功率 survey（D の toy 監査）。

A3 の `hnf_right_inverse` を `n = rκ` の少し大きい toy に広げ、
random binary challenge `C ∈ {0,1}^{n×5n}` に対する右逆元 `H` の
- 右逆元が見つかる割合
- `max |H_ij|` とそのビット長
- Lemma 13 の `2^{O(m^4 log m)}` ヒューリスティックとの差
を記録する。

これは random challenge の toy survey であり、最悪ケースの H ノルムを構成した
わけでも、HNF の多項式時間性を検証したわけでもない。大きい `r, κ` の
論文パラメータへの主張ではない。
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

from . import binding as B
from .mno26_rss_extract import hnf_right_inverse


def _trial(n: int, seed: int) -> dict:
    rng = random.Random(seed)
    a = [[rng.randrange(2) for _ in range(5 * n)] for _ in range(n)]
    t0 = time.perf_counter()
    h = hnf_right_inverse(a)
    elapsed = time.perf_counter() - t0
    if h is None:
        return {"ok": False, "seconds": elapsed}
    flat = [abs(x) for row in h for x in row]
    maximum = max(flat, default=0)
    return {
        "ok": True,
        "max_abs": maximum,
        "bit_length": max(1, maximum).bit_length(),
        "seconds": elapsed,
    }


def survey_n(n: int, trials: int = 10, seed: int = 20261213) -> dict:
    if n < 1:
        raise ValueError("n ≥ 1 が必要")
    if trials < 1:
        raise ValueError("trials ≥ 1 が必要")
    rows = [_trial(n, seed + 1009 * n + i) for i in range(trials)]
    ok = [row for row in rows if row["ok"]]
    bits = [row["bit_length"] for row in ok]
    maxabs = [row["max_abs"] for row in ok]
    m = 5 * n
    lemma13_log2 = (m ** 4) * math.log2(2 * m)
    return {
        "n": n,
        "m": m,
        "trials": trials,
        "successes": len(ok),
        "failures": trials - len(ok),
        "success_rate": len(ok) / trials,
        "max_abs": max(maxabs, default=None),
        "max_bit_length": max(bits, default=None),
        "median_max_bit_length": (statistics.median(bits) if bits else None),
        "mean_max_bit_length": (sum(bits) / len(bits) if bits else None),
        "lemma13_log2_naive": round(lemma13_log2, 3),
        "actual_log2_max": (round(math.log2(max(maxabs)), 3)
                            if maxabs and max(maxabs) > 0 else None),
        "per_trial": rows,
    }


def run_survey(ns: tuple[int, ...] = (2, 4, 6, 8, 10, 12, 16),
               trials: int = 10, seed: int = 20261213) -> dict:
    return {
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "scope": ("random binary challenge の HNF 右逆元 survey。"
                  "toy の n=rκ で、最悪ケース構成や論文パラメータの評価ではない。"),
        "rows": [survey_n(n, trials, seed) for n in ns],
        "caveats": [
            "random binary challenge の有限個の seed だけを試した survey であり、失敗確率の推定ではない。",
            "H の最大係数は seed 依存で分散が大きい。最大値だけを一般的な係数サイズとみなさない。",
            "Lemma 13 の上界は Big-O で、ここでは定数 1 の非常に粗い比較値を使っている。",
            "HNF の実装は小さい整数行列用で、大きな n の多項式時間性や最悪ケースを検証しない。",
            "MNO26 の論文パラメータ・実装パラメータへの攻撃ではない。",
        ],
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_hnf_robustness",
        description="MNO26 RSS の HNF 右逆元の係数サイズ・成功率 toy survey",
    )
    ap.add_argument("--trials", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--ns", default="2,4,6,8,10,12,16",
                    help="カンマ区切りの n=rκ の値")
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    t0 = time.perf_counter()
    ns = tuple(int(x) for x in a.ns.split(",") if x.strip())
    result = run_survey(ns, a.trials, a.seed)
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "random binary challenge の HNF 右逆元 survey。乱数は random.Random。",
    }
    print(json.dumps({
        str(row["n"]): {
            "m": row["m"],
            "success_rate": row["success_rate"],
            "max_bit_length": row["max_bit_length"],
            "median_max_bit_length": row["median_max_bit_length"],
            "lemma13_log2_naive": row["lemma13_log2_naive"],
        }
        for row in result["rows"]
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
