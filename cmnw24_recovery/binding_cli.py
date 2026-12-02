"""binding 調査（§3.1 Definition 3 / §4 / Appendix D）の CLI。

例（リポジトリのルートで実行。--out は既存ファイルなら実行前に拒否する）:
  uv run --offline python -m cmnw24_recovery.binding_cli estimate --q 5 --r 2 --ell 1 --delta 2
  uv run --offline python -m cmnw24_recovery.binding_cli example
  uv run --offline python -m cmnw24_recovery.binding_cli game-a --q 5 --r 2 --ell 1 --delta 2 --setup-seed 0
  uv run --offline python -m cmnw24_recovery.binding_cli survey --q 5 --r 2 --ell 1 --delta 2 --trials 20 \\
      --out results/binding_survey_q5_ell1_v1.json
  uv run --offline python -m cmnw24_recovery.binding_cli game-b --q 5 --r 2 --ell 1 --delta 2 --seed 0 --extra 8
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time
from pathlib import Path

from . import binding as B
from .field import is_prime
from .params import Params


# survey の試行数の上限（seed 列と試行結果をメモリに保持するため）
MAX_TRIALS = 100_000


def _params(a) -> Params:
    if not is_prime(a.q):
        sys.exit(f"q={a.q} は素数でない")
    if min(a.r, a.n, a.kappa, a.tau, a.delta) < 1 or a.r < 2 or a.delta < 2 or a.ell < 0:
        sys.exit("r ≥ 2, δ ≥ 2, n・κ・τ ≥ 1, ℓ ≥ 0 が必要")
    return Params(q=a.q, n=a.n, r=a.r, kappa=a.kappa, tau=a.tau, ell=a.ell, delta=a.delta,
                  gadget_layout=a.gadget_layout)


def _add_params(sp):
    sp.add_argument("--q", type=int, default=5, help="法（素数）")
    sp.add_argument("--r", type=int, default=2)
    sp.add_argument("--n", type=int, default=1)
    sp.add_argument("--kappa", type=int, default=1)
    sp.add_argument("--tau", type=int, default=1)
    sp.add_argument("--ell", type=int, default=1)
    sp.add_argument("--delta", type=int, default=2)
    sp.add_argument("--gadget-layout", choices=("block", "global"), default="block")


def _add_search(sp):
    sp.add_argument("--max-candidates", type=int, default=100_000, help=f"候補数の上限（既定上限 {B.HARD_MAX_CANDIDATES}）")
    sp.add_argument("--allow-large", action="store_true", help="候補数の既定上限を超えることを明示的に許可")
    sp.add_argument("--time-limit", type=float, default=60.0, help="1 試行あたりの時間制限（秒、必須の正の値）")
    sp.add_argument("--order", choices=("lex", "random"), default="lex")
    sp.add_argument("--search-seed", type=int, help="order=random のときの seed")
    sp.add_argument("--progress-every", type=int, default=0, help="何候補ごとに中間結果を出すか（0 で無効）")
    sp.add_argument("--eval-max-points", type=int, default=B.DEFAULT_EVAL_POINT_CAP)
    sp.add_argument("--out", help="結果 JSON（新規ファイルのみ）。中間結果は <out>.progress.jsonl")


def _preflight(a) -> tuple[Path | None, B.ProgressLog]:
    """出力先が既存なら何も書かずに終了する。中間結果ファイルを新規作成する。"""
    out = Path(a.out) if getattr(a, "out", None) else None
    prog = Path(str(out) + ".progress.jsonl") if out else None
    for path in (out, prog):
        if path is not None and path.exists():
            sys.exit(f"既存ファイルは上書きしない: {path}")
    return out, B.ProgressLog(prog)


def _cfg(a) -> B.SearchConfig:
    if not 1 <= a.eval_max_points <= B.MAX_EVAL_POINTS:
        sys.exit(f"--eval-max-points は 1..{B.MAX_EVAL_POINTS}")
    try:
        return B.SearchConfig(max_candidates=a.max_candidates, time_limit=a.time_limit, order=a.order,
                              search_seed=a.search_seed, progress_every=a.progress_every,
                              allow_large=a.allow_large)
    except ValueError as e:
        sys.exit(f"探索設定が不正: {e}")


def _print_estimate(e: dict):
    def large_int(v: int, precision: int = 3) -> str:
        """float(v) を使わず巨大な整数を短い 10 進表記にする。"""
        if v == 0:
            return "0"
        digits = len(str(v)) if v.bit_length() < 4096 else int((v.bit_length() - 1) * math.log10(2)) + 1
        lead_digits = min(precision, digits)
        shift = max(0, v.bit_length() - 4 * lead_digits)
        lead = int(str(v >> shift)[:lead_digits])
        exponent = digits - 1
        return f"{lead / 10**(lead_digits - 1):.{precision - 1}f}e+{exponent}"
    # 2^64 以上は 2^x 表記にする（JSON には厳密値を残すが、画面に数千桁を出さない）
    def num(v, log2v):
        if v is not None and v < 2**64:
            return v
        return f"2^{log2v:.1f}" if math.isfinite(log2v) else "unknown"

    qL = num(e["q_pow_L"], e["log2_q_pow_L"])
    ts = num(e["t_space"], e["log2_t_space"])
    # 巨大な値は None になるので log2 で表示する（桁あふれ・巨大整数の文字列化を避ける）
    bd = (f"{e['birthday_estimate']:.3g}" if e["birthday_estimate"] is not None
          else (f"2^{e['log2_birthday_estimate']:.1f}" if math.isfinite(e["log2_birthday_estimate"]) else "unknown"))
    pg = e["pigeonhole_bound"] if ts == e["t_space"] else f"{ts}+1"
    print(f"[見積もり] q^L = {qL}, t の空間 q^(κnτ) = {ts}, 鳩の巣上限 {pg}, 誕生日目安 ≈ {bd}")
    ops = "unknown" if e["commit_mults_planned"] is None else large_int(e["commit_mults_planned"])
    mem = "unknown" if e["memory_bytes_rough"] is None else f"{large_int(e['memory_bytes_rough'] >> 20, 4)} MiB"
    print(f"  予定候補数 {e['candidates_planned']}（上限 {e['max_candidates']}）, 全列挙={e['full_enumeration_within_cap']}, "
          f"衝突保証={e['collision_guaranteed_within_cap']}, Commit 乗算 ≈ {ops}, "
          f"メモリ目安 ≈ {mem}, 独立検査可能={e['independent_check_feasible']}")
    print(f"  search_scope = {e['search_scope']}")
    print(f"  注意: {B.TIME_LIMIT_NOTE}")


def _finish(a, out, log, res, t0):
    log.close()
    res["run_info"] = {"argv": sys.argv[1:] if a._argv is None else a._argv, "python": platform.python_version(),
                       "platform": platform.platform(), "wall_seconds_cli": time.perf_counter() - t0}
    if out is not None:
        B.write_new_json(out, res)
        print(f"saved: {out}")


def _judge_line(j):
    if j is None:
        return "judge=なし"
    return f"judge: binding_broken={j['binding_broken']} reason={j['reason']} setup={j['setup_kind']}"


def cmd_estimate(a):
    _print_estimate(B.estimate_search(_params(a), a.max_candidates))


def cmd_example(a):
    out, log = _preflight(a)
    t0 = time.perf_counter()
    res = B.run_handpicked_example(a.verifier_seed)
    print(res["scope_note"])
    print(f"setup kind = {res['setup']['kind']}, A = {res['setup']['A']}, t = {res['t']}")
    print(_judge_line(res["judge"]))
    sis = res["judge"]["sis"]
    print(f"SIS: layer j={sis['layer_j']} Δ={sis['delta']} ‖Δ‖∞={sis['delta_norm']} ≤ 2β={sis['bound_2beta']}")
    ev = res["evaluation"]
    print(f"評価: status={ev['status']} z={ev['point']} u={ev['u']} accepted={ev['accepted']} "
          f"challenges={ev['challenges_issued']}")
    _finish(a, out, log, res, t0)


def cmd_game_a(a):
    p = _params(a)
    cfg = _cfg(a)  # 設定の検証を先に済ませ、不正ならファイルを一切作らずに終了する
    pf = B.resource_preflight(p, "A", cfg.max_candidates)
    if not pf["ok"]:
        sys.exit(f"resource preflight: {pf['note']}（概算 {pf['bytes_rough']} B）")
    out, log = _preflight(a)
    if a.weak_A_json:
        try:
            setup = B.adversarial_setup(p, json.loads(a.weak_A_json), a.weak_A_note or "")
        except (ValueError, TypeError) as e:
            sys.exit(f"--weak-A-json が不正: {e}")
        print("注意: 攻撃者が選んだ A（adversarial_weak_A）。random Setup の成功率には数えない")
    else:
        setup = B.random_setup(p, a.setup_seed)
    cfg.progress = log
    t0 = time.perf_counter()
    _print_estimate(B.estimate_search(p, cfg.max_candidates))
    res = B.run_game_a(p, setup, cfg, a.verifier_seed, a.eval_max_points)
    print(f"outcome={res['outcome']} candidates={res['counts']['candidates_tried']} setup={setup.kind} seed={setup.seed}")
    print(_judge_line(res["judge"]))
    if res["evaluation"]:
        print(f"評価観測: {res['evaluation']['status']} z={res['evaluation']['point']} u={res['evaluation']['u']}")
    _finish(a, out, log, res, t0)


def cmd_survey(a):
    p = _params(a)
    cfg = _cfg(a)  # 設定の検証を先に済ませ、不正ならファイルを一切作らずに終了する
    if a.total_time_limit is not None and not (math.isfinite(a.total_time_limit) and a.total_time_limit > 0):
        sys.exit("--total-time-limit は有限の正の秒数")
    pf = B.resource_preflight(p, "A", cfg.max_candidates)
    if not pf["ok"]:
        sys.exit(f"resource preflight: {pf['note']}（概算 {pf['bytes_rough']} B）")
    out, log = _preflight(a)
    cfg.progress = log
    t0 = time.perf_counter()
    _print_estimate(B.estimate_search(p, cfg.max_candidates))
    res = B.survey_random_setups(p, a.setup_seed_start, a.trials, cfg, a.verifier_seed, a.total_time_limit)
    print(f"trials={res['trials']} counts={res['counts']} success_rate={res['success_rate']}")
    print(res["rate_definition"])
    _finish(a, out, log, res, t0)


def cmd_game_b(a):
    p = _params(a)
    cfg = _cfg(a)
    if p.ell > 128:
        sys.exit("resource preflight: ℓ が上限 128 を超える")
    try:
        tamper = [int(x) for x in a.tamper.split(",")] if a.tamper else []
    except ValueError:
        sys.exit("--tamper はカンマ区切りの整数")
    if p.ell * math.log2(p.r) > math.log2(B.MAX_SESSIONS + abs(a.extra) + 1):
        sys.exit("resource preflight: セッション数指数が上限を超える")
    m = p.r**p.ell + a.extra
    if not 1 <= m <= B.MAX_SESSIONS or any(not 0 <= i < m for i in tamper):
        sys.exit(f"セッション数 {m} または tamper 番号が範囲外（1..{B.MAX_SESSIONS}）")
    pf = B.resource_preflight(p, "B", a.max_candidates, sessions=m, extra_sessions=a.extra)
    coll = B.collection_estimate(p, m)
    coll["bytes_rough"] = pf["bytes_rough"]
    if not pf["ok"] or coll["bytes_rough"] is None or coll["bytes_rough"] > B.MAX_RESOURCE_BYTES:
        mem = "unknown" if coll["bytes_rough"] is None else f"{coll['bytes_rough'] / 2**20:.1f} MiB"
        sys.exit(f"resource preflight: 推定メモリ {mem}、上限 {B.MAX_COLLECTION_BYTES / 2**20:.0f} MiB")
    out, log = _preflight(a)
    cfg.progress = log
    t0 = time.perf_counter()
    _print_estimate(B.estimate_search(p, cfg.max_candidates))
    print(f"  収集: {m} セッション, 推定メモリ ≈ {coll['bytes_rough'] / 2**20:.1f} MiB（粗い目安）。"
          "時間制限はソフト: recover は途中で中断できず、終了後に残り時間を確認して探索に進むか決める")
    s = a.seed
    try:
        res = B.run_game_b(p, setup_seed=s, witness_seed=s + 1, verifier_seed=s + 2, eval_verifier_seed=s + 3,
                           extra_sessions=a.extra, cfg=cfg, tamper=tamper, eval_max_points=a.eval_max_points)
    except ValueError as e:
        sys.exit(f"設定が不正: {e}")
    att = res.get("attack") or {}
    print(f"outcome={res['outcome']} sessions={res.get('collection', {}).get('sessions')} "
          f"recover={att.get('recover_status')} rejected={att.get('rejected')} candidates={att.get('candidates_tried')}")
    print(_judge_line(res["judge"]))
    if res.get("evaluation"):
        print(f"評価観測: {res['evaluation']['status']} z={res['evaluation']['point']} u={res['evaluation']['u']}")
    print(f"正解との比較（runner のみ）: {res.get('truth_check')}")
    _finish(a, out, log, res, t0)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cmnw24_recovery.binding_cli",
                                 description="CMNW24 §4 基本コミットメントの binding 小規模調査（正規 opening の探索に限る）")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sp = sub.add_parser("estimate", help="探索前の見積もりだけを表示")
    _add_params(sp)
    sp.add_argument("--max-candidates", type=int, default=100_000)
    sp.set_defaults(fn=cmd_estimate)

    sp = sub.add_parser("example", help="手選びの弱い A の極小例（random Setup の成功ではない）")
    sp.add_argument("--verifier-seed", type=int, default=0)
    sp.add_argument("--out")
    sp.set_defaults(fn=cmd_example)

    sp = sub.add_parser("game-a", help="公開パラメータだけから衝突を探す")
    _add_params(sp)
    _add_search(sp)
    sp.add_argument("--setup-seed", type=int, default=0)
    sp.add_argument("--weak-A-json", help="攻撃者が選ぶ A（JSON）。指定時は adversarial_weak_A と記録")
    sp.add_argument("--weak-A-note")
    sp.add_argument("--verifier-seed", type=int, default=0)
    sp.set_defaults(fn=cmd_game_a)

    sp = sub.add_parser("survey", help="random Setup を複数 seed で試し、母数と seed を保存")
    _add_params(sp)
    _add_search(sp)
    sp.add_argument("--setup-seed-start", type=int, default=0)
    sp.add_argument("--trials", type=int, default=10)
    sp.add_argument("--total-time-limit", type=float, help="全体の時間制限（秒）。超えた試行は not_run_time_limit")
    sp.add_argument("--verifier-seed", type=int, default=0)
    sp.set_defaults(fn=cmd_survey)

    sp = sub.add_parser("game-b", help="honest 対話を収集・recover した後に別 opening を探す")
    _add_params(sp)
    _add_search(sp)
    sp.add_argument("--seed", type=int, default=0, help="setup=seed, witness=seed+1, verifier=seed+2, 評価=seed+3")
    sp.add_argument("--extra", type=int, default=8, help="r^ℓ に追加するセッション数（負なら不足させる）")
    sp.add_argument("--tamper", help="改ざんする transcript 番号（カンマ区切り）")
    sp.set_defaults(fn=cmd_game_b)

    a = ap.parse_args(argv)
    a._argv = list(argv) if argv is not None else None
    if a.cmd == "survey" and not 1 <= a.trials <= MAX_TRIALS:
        sys.exit(f"--trials は 1..{MAX_TRIALS}")
    a.fn(a)


if __name__ == "__main__":
    main()
