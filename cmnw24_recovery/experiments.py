"""実験の本体。CLI から呼ばれ、結果を dict（JSON 化可能）で返す。

観測条件（全実験共通）:
- 公開行列 A、コミットメント t、評価点（X_j）、評価値 u、witness ω を固定する。
- セッションごとに検証者のチャレンジ C_1..C_ℓ だけを独立に一様サンプリングし、毎回最初から実行する。
- 乱数は再現性のため random.Random(seed) を使う（暗号用乱数ではない）。
- 復元関数 recover() には公開情報（params, statement, transcripts）だけを渡す。
  真の witness との比較は復元後に実験側で行う。
"""

from __future__ import annotations

import random
import signal
import statistics
import time
from contextlib import contextmanager

from .cost import estimate
from .field import prev_prime
from .oracle import target_ranks
from .params import Params
from .recovery import recover
from .scheme import make_instance, random_challenge, run_session


class Budget(Exception):
    """時間予算切れ。"""


@contextmanager
def time_budget(seconds: float | None):
    """SIGALRM で時間制限をかける（Unix 専用）。超えたら Budget 例外。"""
    if not seconds:
        yield
        return

    def handler(signum, frame):
        raise Budget()

    old = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old)


def gen_sessions(p, stmt, wit, m, rng):
    return [run_session(p, stmt, wit, lambda i: random_challenge(p, rng)) for _ in range(m)]


def compare_with_truth(res, wit) -> dict:
    out = {"status": res.status}
    if res.witness is not None:
        out["f_equal"] = res.witness.f == wit.f
        out["s_equal"] = [a == b for a, b in zip(res.witness.s, wit.s)]
    else:
        out["partial_s_equal"] = [None if s is None else s == t for s, t in zip(res.partial.get("s", []), wit.s)]
    return out


# ---- 小規模: 密な線形モデルとの比較 ----
def run_small(p: Params, seeds: list[int], ms: list[int]) -> dict:
    rows = []
    for seed in seeds:
        rng = random.Random(seed)
        stmt, wit = make_instance(p, rng)
        trs = gen_sessions(p, stmt, wit, max(ms), rng)
        res_all = recover(p, stmt, trs)
        for m in ms:
            sub = trs[:m]
            full = target_ranks(p, stmt, sub, "full", truth=wit)
            yo = target_ranks(p, stmt, sub, "y_only")
            res = recover(p, stmt, sub)
            rows.append(
                {
                    "seed": seed,
                    "m": m,
                    "full": {k: full[k] for k in full if k.startswith("s") or k == "f"},
                    "full_consistent_with_truth": full["consistent_with_truth"],
                    "y_only": {k: yo[k] for k in yo if k.startswith("s") or k == "f"},
                    "structured_status": res.status,
                    "structured_layer_ranks": [L.rank for L in res.layers],
                    "truth_match": compare_with_truth(res, wit),
                }
            )
        rows.append({"seed": seed, "first_full_at_structured": res_all.layers[-1].first_full_at})
    # 集計: m ごとに f と s_ℓ の対象ランクの最小/中央値/最大
    agg = []
    for m in ms:
        sel = [r for r in rows if r.get("m") == m]
        key = f"s{p.ell}"
        def stats(model, name):
            v = [r[model][name][0] for r in sel]
            return (min(v), statistics.median(v), max(v), sel[0][model][name][1])
        agg.append(
            {
                "m": m,
                "full_f": stats("full", "f"),
                "full_s_ell": stats("full", key),
                "y_only_f": stats("y_only", "f"),
                "y_only_s_ell": stats("y_only", key),
                "recovered_fraction": sum(r["structured_status"] == "recovered" for r in sel) / len(sel),
                "all_recovered_match_truth": all(
                    r["truth_match"].get("f_equal", True) and all(r["truth_match"].get("s_equal", [True])) for r in sel
                ),
                "full_model_unique_f_fraction": sum(r["full"]["f"][0] == r["full"]["f"][1] for r in sel) / len(sel),
            }
        )
    firsts = [r["first_full_at_structured"] for r in rows if "first_full_at_structured" in r]
    return {"params": estimate(p)["params"], "rows": rows, "aggregate": agg, "first_full_at": firsts}


# ---- 大規模: 構造化復元のみ ----
def run_scale(p: Params, seed: int, extra: int, budget: float | None, deficient_check: bool = True) -> dict:
    """r^ℓ + extra 件のセッションを観測して復元し、さらに r^ℓ − 1 件でランク不足を確認する。"""
    out: dict = {"params": estimate(p)["params"], "estimate": estimate(p), "seed": seed, "extra": extra}
    t_start = time.perf_counter()
    try:
        with time_budget(budget):
            rng = random.Random(seed)
            t0 = time.perf_counter()
            stmt, wit = make_instance(p, rng)
            out["seconds_instance"] = time.perf_counter() - t0
            m = p.r**p.ell + extra
            t0 = time.perf_counter()
            trs = gen_sessions(p, stmt, wit, m, rng)
            out["seconds_sessions"] = time.perf_counter() - t0
            out["sessions"] = m
            res = recover(p, stmt, trs)
            out["recovery"] = {
                "status": res.status,
                "layers": [L.__dict__ for L in res.layers],
                "rejected": res.rejected,
                "checks": res.checks,
                "seconds": res.seconds,
            }
            out["truth"] = compare_with_truth(res, wit)
            if deficient_check:
                k = p.r**p.ell - 1
                res2 = recover(p, stmt, trs[:k])
                out["deficient_run"] = {
                    "sessions": k,
                    "status": res2.status,
                    "layers": [L.__dict__ for L in res2.layers],
                    "witness_returned": res2.witness is not None,
                    "partial_truth": compare_with_truth(res2, wit),
                    "seconds": res2.seconds,
                }
            out["completed"] = True
    except Budget:
        out["completed"] = False
        out["note"] = f"時間予算 {budget}s を超えたため打ち切り（未達）"
    out["seconds_total"] = time.perf_counter() - t_start
    return out


# ---- プリセット ----
Q60 = None


def q60() -> int:
    """q ≈ 2^60（Table 4 の log q = 60、Table 5 の q ≈ 2^60 に合わせた 2^60 未満の最大素数）。"""
    global Q60
    if Q60 is None:
        Q60 = prev_prime(2**60)
    return Q60


def presets() -> dict[str, Params]:
    q = q60()
    return {
        # 進捗資料と同じ極小設定（q=257, r=2, ℓ=2, δ=2 → α=9, L=8）
        "tiny": Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2),
        # n, κ > 1 の小規模
        "small-k2": Params(q=7681, n=2, r=2, kappa=2, tau=1, ell=2, delta=16),
        # 以下は L = 2^15（Table 5 の最小の L と同じ係数数）を基本方式で作ったもの
        "L15-r32-a3": Params(q=q, n=1, r=32, kappa=1, tau=1, ell=2, delta=2**20),  # α=3（Table 4, L=2^12 列）
        "L15-r32-a4": Params(q=q, n=1, r=32, kappa=1, tau=1, ell=2, delta=2**15),  # α=4（Table 4, L=2^16 列）
        "L15-r16-k8": Params(q=q, n=1, r=16, kappa=8, tau=1, ell=2, delta=2**20),  # κ=8（記号は同じだが意味が違う）
        "L15-r8-l4": Params(q=q, n=1, r=8, kappa=1, tau=1, ell=4, delta=2**20),
        # 途中の規模（外挿用）
        "L9-r8-a3": Params(q=q, n=1, r=8, kappa=1, tau=1, ell=2, delta=2**20),
        "L12-r16-a3": Params(q=q, n=1, r=16, kappa=1, tau=1, ell=2, delta=2**20),
    }
