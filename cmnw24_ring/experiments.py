"""Appendix A 方式の実験本体（CLI から呼ぶ）。結果は JSON 化できる dict で返す。

観測条件:
- A1, A2, t, 評価点 z（→ x0, x1, x2）, u, witness (s1, s2) を固定し、セッションは毎回最初から実行する。
  検証者のチャレンジ c1, P, B, c2 だけをセッションごとに独立に引く。
- 乱数は再現性のため random.Random(seed)（暗号用乱数ではない）。
- recover() には公開情報だけを渡す。真の witness との比較は復元後にここで行う。

資源の上限:
- 時間：SIGALRM（Unix 専用）。超えたら TimeBudget 例外で打ち切る。
- メモリ：macOS では setrlimit(RLIMIT_AS) が効かないため、監視スレッドが 0.1 秒ごとに
  ru_maxrss（最大常駐メモリ）を見て、上限を超えたら SIGUSR1 で主スレッドに MemoryBudget を送る。
  ポーリングなので上限をわずかに超えてから止まる「ソフト上限」である。
"""

from __future__ import annotations

import copy
import os
import random
import resource
import signal
import sys
import threading
import time
from contextlib import contextmanager

from .oracle import linear_model_analysis
from .params import ADJUSTED_TABLE4, TABLE4, RingParams, adjustment_info, provenance_fields
from .recovery import recover
from .scheme import Prover, make_instance, ring_of, run_session, verify


class TimeBudget(Exception):
    pass


class MemoryBudget(Exception):
    pass


def peak_rss_bytes() -> int:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r if sys.platform == "darwin" else r * 1024  # macOS はバイト、Linux は KiB


@contextmanager
def budget(seconds: float | None, mem_bytes: int | None):
    stop = threading.Event()

    def on_alarm(signum, frame):
        raise TimeBudget()

    def on_usr1(signum, frame):
        raise MemoryBudget()

    old_alrm = signal.signal(signal.SIGALRM, on_alarm)
    old_usr1 = signal.signal(signal.SIGUSR1, on_usr1)

    def watch():
        while not stop.wait(0.1):
            if mem_bytes and peak_rss_bytes() > mem_bytes:
                os.kill(os.getpid(), signal.SIGUSR1)
                return

    th = threading.Thread(target=watch, daemon=True)
    try:
        # タイマーを設定した直後（yield 前）に期限切れになっても finally で復旧する。
        th.start()
        if seconds:
            signal.setitimer(signal.ITIMER_REAL, seconds)
        yield
    finally:
        stop.set()
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, old_alrm)
        signal.signal(signal.SIGUSR1, old_usr1)


# ---- 費用見積もり ----
def op_counts(p: RingParams, m: int) -> dict:
    """R_q の積の回数（M）と Z_q のスカラー演算回数（Z）を数える。"""
    n, a = p.n, p.alpha
    w1, w2 = p.r1 * n * a, p.r2 * n * a
    W = w2 * p.d
    K1, K2 = p.r0, p.r0 * p.r1
    commit = p.r0 * p.r1 * n * w2 + p.r0 * n * w1
    prover_M = p.r0 * w1 + p.r0 * p.r1 * w2 + p.r1 * w2 + p.l * p.r1 * w2 + p.r1 * w2 + p.r0 * p.r1 * p.r2 * n + p.r0 * p.r1  # 最後の 2 項は v0
    prover_Z = 2 * p.lam * p.r1 * W + p.l * p.lam * W  # p の計算（2 回の和）と B·P
    verify_M = n * w1 + n * w2 + w2 + p.l * w2 + p.r0 + p.r1 * 3 + 2 * n * (p.r0 + p.r1)
    verify_Z = p.l * p.lam * W
    solve_M = (K1 * m * w1 * 2 + K2 * m * w2 * 2 + K1 * m * (K1 + m) + K2 * m * (K2 + m))
    return {
        "commit_M": commit, "prover_M_per_session": prover_M, "prover_Z_per_session": prover_Z,
        "verify_M_per_session": verify_M, "verify_Z_per_session": verify_Z, "solve_M": solve_M,
    }


def calibrate(p: RingParams) -> dict:
    """この環境での 1 回あたりの時間を実測する（R_q の積＋累積、Z_q のスカラー演算）。"""
    R = ring_of(p)
    rng = random.Random(0)
    xs = [R.enc([rng.randrange(p.q) for _ in range(p.d)]) for _ in range(400)]
    ys = [R.enc([rng.randrange(p.delta) for _ in range(p.d)]) for _ in range(400)]
    t = time.perf_counter()
    for _ in range(5):
        R.dec(sum(a * b for a, b in zip(xs, ys)))
    mul_s = (time.perf_counter() - t) / 2000
    t = time.perf_counter()
    enc_n = 2000
    for _ in range(enc_n):
        R.enc([1] * p.d)
    enc_s = (time.perf_counter() - t) / enc_n
    row = bytes(rng.randrange(3) for _ in range(20000))
    acc = [0] * 20000
    t = time.perf_counter()
    for _ in range(20):
        acc = [u + 12345 * c for u, c in zip(acc, row)]
    z_s = (time.perf_counter() - t) / 400000
    return {"ring_mul_acc_s": mul_s, "ring_enc_s": enc_s, "zq_op_s": z_s}


def estimate(p: RingParams, m: int, recover_runs: int = 4) -> dict:
    """時間とメモリの事前見積もり。実測した単価 × 演算回数。"""
    c = op_counts(p, m)
    cal = calibrate(p)
    tm, tz = cal["ring_mul_acc_s"] + cal["ring_enc_s"], cal["zq_op_s"]
    sess = (c["prover_M_per_session"] + c["verify_M_per_session"]) * tm + \
        (c["prover_Z_per_session"] + c["verify_Z_per_session"]) * tz
    per_verify = c["verify_M_per_session"] * tm + c["verify_Z_per_session"] * tz
    per_prover = c["prover_M_per_session"] * tm + c["prover_Z_per_session"] * tz
    t_commit = c["commit_M"] * tm
    # recover 1 回 = m 件の検証 + 解法 + 自己検査（再コミット相当 + m 件の証明者再実行）
    t_recover = m * per_verify + c["solve_M"] * tm + t_commit + m * per_prover
    total = t_commit + m * sess + recover_runs * t_recover
    # メモリ：係数 1 個 ≈ 40 B（int 32 B + リストのポインタ 8 B）、enc 済み 1 個 ≈ kbytes·d + 32 B
    d = p.d
    elem_list = 56 + 40 * d
    elem_enc = ring_of(p).kbytes * d + 32
    dm = p.dims()
    nA = dm["A1"][0] * dm["A1"][1] + dm["A2"][0] * dm["A2"][1]
    mem_static = nA * (elem_list + elem_enc) + (dm["s1"] + dm["s2"]) * (elem_list + elem_enc) + dm["f"] * elem_list * 2
    per_tr = p.lam * dm["P"][1] + (dm["y1"] + dm["y2"] + dm["gamma"] + dm["v0"] + dm["v1"]) * elem_list + dm["p"] * 40
    mem = mem_static + m * per_tr + (dm["e"] * (elem_list + elem_enc)) * 2 + p.lam * dm["P"][1] * 8
    # 出自（プリセット名・全パラメータ・論文値か調整済みか）を先頭に置き、JSON だけで設定を特定できるようにする
    prov = provenance_fields(p)
    return {**prov, "inputs": {"preset": prov["preset"], "sessions": m, "recover_runs": recover_runs},
            "ops": c, "calibration": cal, "sessions": m,
            "seconds": {"commit": t_commit, "per_session": sess, "per_verify": per_verify, "per_recover": t_recover,
                        "total_with_recover_runs": total, "recover_runs": recover_runs},
            "memory_bytes": {"static": mem_static, "per_transcript": per_tr, "total": mem}}


# ---- 小規模 ----
def run_small(p: RingParams, seeds: list[int], with_oracle: bool = True) -> dict:
    p.require_capacity()  # 容量不足の設定は 1 件目のインスタンスを作る前に拒否する
    K = p.r0 * p.r1
    rows = []
    for seed in seeds:
        rng = random.Random(seed)
        stmt, wit = make_instance(p, rng)
        prover = Prover(p, stmt, wit)
        trs = [run_session(p, stmt, prover, rng) for _ in range(K + 1)]
        rejected = sum(not verify(p, stmt, tr)[0] for tr in trs)
        for m in range(K + 2):
            res = recover(p, stmt, trs[:m])
            row = {"seed": seed, "m": m, "status": res.status,
                   "s1_status": res.layers["s1"]["status"], "s2_status": res.layers["s2"]["status"],
                   "f_equal": None if res.f is None else res.f == wit.f[: p.L],
                   "s1_equal": None if res.s1 is None else res.s1 == wit.s1,
                   "s2_equal": None if res.s2 is None else res.s2 == wit.s2,
                   "checks": res.checks, "honest_rejected_total": rejected}
            if with_oracle:
                full = linear_model_analysis(p, stmt, trs[:m], "full")
                yo = linear_model_analysis(p, stmt, trs[:m], "y_only")
                row.update({"full_rank": full["rank"], "unknowns": full["unknowns"],
                            "full_f_undetermined_dim": full["f_undetermined_dim"],
                            "y_only_f_undetermined_dim": yo["f_undetermined_dim"], "f_dim": full["f_dim"]})
            rows.append(row)
    return {"params": p.summary(), "seeds": seeds, "K_s1": p.r0, "K_s2": K, "rows": rows}


# ---- 実規模 ----
def run_scale(p: RingParams, seed: int, extra: int, seconds: float, mem_bytes: int) -> dict:
    # 容量不足は予算内で打ち切る「未達」ではなく設定の誤りなので、結果 dict を作らず例外にする
    p.require_capacity()
    K1, K2 = p.r0, p.r0 * p.r1
    m_total = K2 + extra
    out = {"params": p.summary(), "seed": seed, "sessions_planned": m_total,
           "budget": {"seconds": seconds, "memory_bytes": mem_bytes, "memory_cap_kind": "soft (ru_maxrss polling)"},
           "phases": {}, "completed": False}
    if p.label in ADJUSTED_TABLE4:
        # 論文値ではない調整プリセット。結果 JSON だけを見ても表の列と混同しないよう差分を残す
        out["adjusted_from_table4"] = adjustment_info(p.label)
    elif p.label.startswith("table4-L2^"):
        row = int(p.label.split("^")[1])
        out["table4_row"] = TABLE4[row]
    T0 = time.perf_counter()
    phase = "estimate"
    try:
        with budget(seconds, mem_bytes):
            phase = "instance"
            t = time.perf_counter()
            rng = random.Random(seed)
            stmt, wit = make_instance(p, rng)
            out["phases"]["instance_s"] = round(time.perf_counter() - t, 2)

            phase = "sessions"
            t = time.perf_counter()
            prover = Prover(p, stmt, wit)
            vrng = random.Random(seed + 1)  # 検証者の乱数
            trs, verdicts, per = [], [], []
            for k in range(m_total):
                t1 = time.perf_counter()
                tr = run_session(p, stmt, prover, vrng)
                t2 = time.perf_counter()
                ok, why = verify(p, stmt, tr)
                t3 = time.perf_counter()
                trs.append(tr)
                verdicts.append(why)
                per.append((round(t2 - t1, 2), round(t3 - t2, 2)))
                out["phases"]["sessions_done"] = k + 1
            out["phases"]["sessions_s"] = round(time.perf_counter() - t, 2)
            out["phases"]["per_session_prove_verify_s"] = per
            out["honest_accepted"] = sum(not w for w in verdicts)
            out["honest_rejected_reasons"] = [w for w in verdicts if w]
            R = ring_of(p)
            out["observed_norms"] = {
                "y1_max": max(R.norm_vec(tr.y1) for tr in trs), "y2_max": max(R.norm_vec(tr.y2) for tr in trs),
                "p_max": max(abs(R.center(x)) for tr in trs for x in tr.p),
                "beta1": p.beta1, "beta2": p.beta2, "beta_p": p.beta_p,
            }
            on = out["observed_norms"]
            out["proof_bytes_observed_norms"] = p.proof_bits(on["y1_max"], on["y2_max"], on["p_max"]) // 8

            phase = "tamper"
            bad = copy.deepcopy(trs[0])
            bad.y2[0] = R.add(bad.y2[0], R.const(1))
            out["tampered_y2_verdict"] = verify(p, stmt, bad)
            bad2 = copy.deepcopy(trs[0])
            bad2.gamma[0] = R.add(bad2.gamma[0], R.const(1))
            out["tampered_gamma_verdict"] = verify(p, stmt, bad2)

            runs = [("below_r0", trs[:K1 - 1]), ("below_r0r1", trs[:K2 - 1]),
                    ("exactly_r0r1", trs[:K2]), ("all_plus_tampered", [bad] + trs)]
            out["recover_runs"] = []
            for name, sub in runs:
                phase = f"recover:{name}"
                t = time.perf_counter()
                res = recover(p, stmt, sub)
                r = {"name": name, "m_input": len(sub), "status": res.status, "rejected": res.rejected,
                     "layers": {k: {kk: vv for kk, vv in v.items() if kk != "pivot_rows"} for k, v in res.layers.items()},
                     "checks": res.checks, "seconds": res.seconds, "wall_s": round(time.perf_counter() - t, 2),
                     # ここから下は実験側での正解比較（recover には渡していない）
                     "truth": {"f_equal": None if res.f is None else res.f == wit.f[: p.L],
                               "s1_equal": None if res.s1 is None else res.s1 == wit.s1,
                               "s2_equal": None if res.s2 is None else res.s2 == wit.s2}}
                out["recover_runs"].append(r)
            out["completed"] = True
    except TimeBudget:
        out["aborted"] = f"time budget exceeded during phase {phase}"
    except MemoryBudget:
        out["aborted"] = f"memory budget exceeded during phase {phase}"
    out["seconds_total"] = round(time.perf_counter() - T0, 2)
    out["peak_rss_bytes"] = peak_rss_bytes()
    return out
