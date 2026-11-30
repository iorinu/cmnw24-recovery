"""Appendix A 方式の実験 CLI。

例:
  uv run --offline python -m cmnw24_ring.cli params --preset table4-12
  uv run --offline python -m cmnw24_ring.cli estimate --preset table4-12
  # L=2^16 列は表の値のままでは容量不足。n だけ 69→71 にした論文値ではない調整プリセット
  uv run --offline python -m cmnw24_ring.cli estimate --preset table4-16-adjusted-n71
  uv run --offline python -m cmnw24_ring.cli small --preset tiny-d4 --seeds 10 --out results/table4_small_tiny-d4.json
  uv run --offline python -m cmnw24_ring.cli scale --preset table4-12 --budget 1800 --mem-gb 4 --out results/table4_scale_L12.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

from .experiments import estimate, run_scale, run_small
from .params import ADJUSTED_TABLE4, TABLE4, adjustment_info, all_presets
from .table5_profile import l25_profile, tiny_profile
from .table5_protocol import run_tiny

ROOT = Path(__file__).resolve().parent.parent


def save(obj, path):
    if not path:
        return
    out = Path(path).resolve()
    # リポジトリ外には書かない・既存の結果は上書きしない
    if ROOT not in out.parents:
        sys.exit(f"リポジトリ外には保存しない: {out}")
    if out.exists():
        sys.exit(f"既存ファイルは上書きしない: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=str))
    print(f"saved: {out.relative_to(ROOT)}")


def require_runnable(p):
    """実験（small / scale）の前に容量を検査する。params / estimate は不足していても観察用に動かす。"""
    try:
        p.require_capacity()
    except ValueError as e:
        sys.exit(f"実行を拒否: {e}\n（params / estimate では引き続き値と見積もりを確認できる）")


def check_out(path):
    if path:
        out = Path(path).resolve()
        if ROOT not in out.parents or out.exists():
            sys.exit(f"保存先が不正（リポジトリ外か既存）: {out}")


def cmd_params(a):
    p = all_presets()[a.preset]
    s = p.summary()
    # 調整プリセット（table4-16-adjusted-n71 など）は表そのものの値ではないので "table4" キーを付けず、差分を別キーで示す
    if a.preset in ADJUSTED_TABLE4:
        s["adjusted_from_table4"] = adjustment_info(a.preset)
    elif a.preset.startswith("table4-"):
        s["table4"] = TABLE4[int(a.preset.split("-")[1])]
    print(json.dumps(s, ensure_ascii=False, indent=1))
    save(s, a.out)


def cmd_table5_params(a):
    # ここでは optional GPU 配列ライブラリを import せず、実験次元だけを表示する。
    p = tiny_profile() if a.preset == "table5-inspired-tiny" else l25_profile()
    print(json.dumps(p.metadata(), ensure_ascii=False, indent=1))


def cmd_table5_small(a):
    if a.backend != "cuda":
        sys.exit("Table5 small は --backend cuda が必須です")
    _table5_run_args(a)
    from .table5_experiments import run_table5_tiny
    # 予算超過・出力先不正・CuPy 不在などの運用ミスは cmd_table5_run と同じく
    # メッセージ付きの終了にする（生の traceback を出さない）。
    try:
        result = run_table5_tiny(a.seed, a.budget, a.mem_gb, a.gpu_gb, a.out)
    except (ImportError, RuntimeError, ValueError, MemoryError) as exc:
        sys.exit(f"Table5 CUDA 実験を開始/継続できません: {exc}")
    print(json.dumps(result, ensure_ascii=False, indent=1, default=str))
    if (result.get("completed") is not True or result.get("full_experiment_completed") is not True
            or result.get("table5_bridge_gate") is not True):
        sys.exit("Table5 small did not complete all required recovery gates")


def _table5_run_args(a):
    if a.backend != "cuda":
        sys.exit("Table5 run は --backend cuda が必須です")
    if not a.out:
        sys.exit("--out は必須です")
    if a.seed < 0 or not all(math.isfinite(v) and v > 0
                             for v in (a.budget, a.mem_gb, a.gpu_gb)):
        sys.exit("seed は非負、budget/mem-gb/gpu-gb は有限な正数が必要です")
    check_out(a.out)


def cmd_table5_plan(a):
    from .table5_experiments import table5_memory_plan
    profile = tiny_profile() if a.preset == "table5-inspired-tiny" else l25_profile()
    count = a.sessions if a.sessions is not None else profile.K + 2
    if count < 1:
        sys.exit("sessions は正整数が必要です")
    print(json.dumps({"profile": profile.metadata(), "sessions": count,
                      "memory_plan": table5_memory_plan(profile, count)}, ensure_ascii=False, indent=1))


def cmd_table5_run(a):
    _table5_run_args(a)
    if a.cmd == "table5-pilot" and not 1 <= a.sessions <= 3:
        sys.exit("pilot sessions は1..3です")
    profile = l25_profile() if a.preset == "table5-inspired-l25" else tiny_profile()
    if a.cmd == "table5-scale" and profile.label != "table5-inspired-l25":
        sys.exit("table5-scale は固定 l25 preset のみ受け付けます")
    if a.cmd == "table5-pilot" and profile.label != "table5-inspired-l25":
        sys.exit("table5-pilot は実寸 l25 preset のみ受け付けます")
    if a.cmd == "table5-scale" and a.extra < 0:
        sys.exit("extra は非負整数が必要です")
    count = a.sessions if a.cmd == "table5-pilot" else profile.K + a.extra
    from .table5_experiments import run_table5_cuda
    try:
        result = run_table5_cuda(profile, a.seed, count, a.budget, a.mem_gb, a.gpu_gb,
                                 a.out, pilot=a.cmd == "table5-pilot")
    except (ImportError, RuntimeError, ValueError, MemoryError) as exc:
        sys.exit(f"Table5 CUDA 実験を開始/継続できません: {exc}")
    if result.get("completed") is not True:
        sys.exit(f"未達: {result.get('aborted', result.get('error', 'incomplete'))}")
    if a.cmd == "table5-scale":
        if (result.get("full_experiment_completed") is not True
                or result.get("table5_bridge_gate") is not True):
            sys.exit("Table5 scale did not complete all required recovery gates")
    elif result.get("full_experiment_completed") is not False:
        sys.exit("Table5 pilot must remain a partial run")


def cmd_estimate(a):
    p = all_presets()[a.preset]
    check_out(a.out)  # 既存の結果 JSON を指していたら校正（実測）より前に止める
    m = a.sessions or p.r0 * p.r1 + 2
    e = estimate(p, m)
    sec, mem = e["seconds"], e["memory_bytes"]
    if p.capacity < p.L:
        print(f"注意: 容量不足（容量 {p.capacity} < L = {p.L}）。見積もりは参考値で、small / scale は実行を拒否する")
    if a.preset in ADJUSTED_TABLE4:
        ch = ", ".join(f"{k}: {v['table4']} → {v['adjusted']}" for k, v in adjustment_info(a.preset)["changes"].items())
        print(f"注意: 論文 Table 4 の値ではない（{ch}）。証明サイズ・安全性は Table 4 の列と同じとは言えない")
    print(f"{p.label}: 1 回の R_q 積＋累積 {e['calibration']['ring_mul_acc_s']*1e6:.1f} µs, "
          f"Z_q 演算 {e['calibration']['zq_op_s']*1e9:.0f} ns")
    print(f"  演算回数: {e['ops']}")
    print(f"  予測時間: commit {sec['commit']:.1f}s, 1 セッション（証明+検証） {sec['per_session']:.1f}s, "
          f"recover 1 回 {sec['per_recover']:.1f}s, 合計（{m} セッション + recover {sec['recover_runs']} 回） "
          f"{sec['total_with_recover_runs']:.0f}s")
    print(f"  予測メモリ: 静的 {mem['static']/2**20:.0f} MiB, トランスクリプト 1 件 {mem['per_transcript']/2**20:.1f} MiB, "
          f"合計 {mem['total']/2**20:.0f} MiB")
    save(e, a.out)


def cmd_small(a):
    p = all_presets()[a.preset]
    require_runnable(p)
    check_out(a.out)
    res = run_small(p, list(range(a.seed, a.seed + a.seeds)), with_oracle=not a.no_oracle)
    by_m = {}
    for r in res["rows"]:
        by_m.setdefault(r["m"], []).append(r)
    print(f"{p.label}: K(s1)={res['K_s1']}, K(s2)={res['K_s2']}, seeds={len(res['seeds'])}")
    print("m | 構造化で復元 | f=正解 | s1 決定 | full で f 一意 | y2 のみで f 一意")
    for m, rs in sorted(by_m.items()):
        rec = sum(r["status"] == "recovered" for r in rs)
        feq = all(r["f_equal"] for r in rs if r["f_equal"] is not None)
        s1 = sum(r["s1_status"] == "recovered" for r in rs)
        full = sum(r.get("full_f_undetermined_dim") == 0 for r in rs)
        yo = sum(r.get("y_only_f_undetermined_dim") == 0 for r in rs)
        print(f"{m:>2} | {rec}/{len(rs)} | {feq} | {s1}/{len(rs)} | {full}/{len(rs)} | {yo}/{len(rs)}")
    save(res, a.out)


def cmd_scale(a):
    p = all_presets()[a.preset]
    require_runnable(p)  # 見積もり（校正の実測を含む）より前に拒否する
    check_out(a.out)
    if a.backend == 'cuda':
        return cmd_cuda(a, p, pilot=False)
    m = p.r0 * p.r1 + a.extra
    e = estimate(p, m)
    print(f"[見積もり] 予測 {e['seconds']['total_with_recover_runs']:.0f}s, "
          f"{e['memory_bytes']['total']/2**20:.0f} MiB / 上限 {a.budget}s, {a.mem_gb} GiB")
    if e["seconds"]["total_with_recover_runs"] > a.budget:
        print("  注意: 予測時間が時間上限を超えている（途中で打ち切られる可能性が高い）")
    res = run_scale(p, a.seed, a.extra, a.budget, int(a.mem_gb * 2**30))
    res["estimate"] = e
    if res["completed"]:
        print(f"honest accepted {res['honest_accepted']}/{res['sessions_planned']}, "
              f"tampered y2 → {res['tampered_y2_verdict']}, tampered γ → {res['tampered_gamma_verdict']}")
        for r in res["recover_runs"]:
            print(f"  {r['name']:>18}: m={r['m_input']} status={r['status']} rejected={r['rejected']} "
                  f"s1={r['layers']['s1']['status']} s2={r['layers']['s2']['status']} truth={r['truth']} "
                  f"checks={r['checks']} {r['wall_s']}s")
    else:
        print(f"未達: {res.get('aborted')}  phases={res['phases']}")
    print(f"合計 {res['seconds_total']}s, peak RSS {res['peak_rss_bytes']/2**20:.0f} MiB")
    save(res, a.out)


def cmd_cuda(a, p=None, pilot=True):
    p = p or all_presets()[a.preset]
    require_runnable(p)
    check_out(a.out)
    if not a.out:
        sys.exit('CUDA 実験は強制終了時の進捗を残すため --out が必要')
    if a.backend != 'cuda':
        sys.exit('pilot は --backend cuda を指定する')
    sessions = a.sessions if pilot else p.r0*p.r1+a.extra
    try:
        # optional 依存は CUDA を明示的に要求したときだけ読み込む。
        from .cuda_experiments import run_cuda
        result = run_cuda(p,a.seed,sessions,a.budget,a.mem_gb,a.gpu_gb,a.out,pilot=pilot)
    except ImportError as exc:
        sys.exit(f'CUDA optional 依存が不足しています。uv sync --extra gpu を実行してください: {exc}')
    except (RuntimeError,ValueError) as exc:
        sys.exit(f'CUDA 実験を開始/継続できません: {exc}')
    if not result['completed']:
        sys.exit(f"未達: {result.get('aborted',result.get('error'))}")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cmnw24_ring", description="CMNW24 Appendix A（Table 4）方式の反復観測による復元実験")
    sub = ap.add_subparsers(dest="cmd", required=True)
    t5 = sub.add_parser("table5-params", help="Table5-inspired scalar/ring profile dimensions (stdlib only)")
    t5.add_argument("--preset", choices=("table5-inspired-l25", "table5-inspired-tiny"),
                     default="table5-inspired-l25")
    t5.set_defaults(fn=cmd_table5_params)
    t5s = sub.add_parser("table5-small", help="d=256 Table5-inspired CUDA complete-recovery test profile")
    t5s.add_argument("--preset", choices=("table5-inspired-tiny",), default="table5-inspired-tiny")
    t5s.add_argument("--backend", choices=("cuda",), required=True)
    t5s.add_argument("--seed", type=int, default=0)
    t5s.add_argument("--out", required=True, help="結果 JSON の保存先（リポジトリ内・新規ファイルのみ）")
    for key, default in (("budget", None), ("mem-gb", None), ("gpu-gb", None)):
        t5s.add_argument("--"+key, type=float, required=True, dest=key.replace('-', '_'))
    t5s.set_defaults(fn=cmd_table5_small)
    t5p = sub.add_parser("table5-plan", help="Table5 profile の CUDA 不使用資源計画")
    t5p.add_argument("--preset", choices=("table5-inspired-l25", "table5-inspired-tiny"), default="table5-inspired-l25")
    t5p.add_argument("--sessions", type=int)
    t5p.set_defaults(fn=cmd_table5_plan)
    for name in ("table5-pilot", "table5-scale"):
        sp = sub.add_parser(name, help="Table5-inspired explicit CUDA experiment")
        sp.add_argument("--preset", choices=("table5-inspired-l25", "table5-inspired-tiny"), default="table5-inspired-l25")
        sp.add_argument("--backend", choices=("cuda",), required=True)
        sp.add_argument("--seed", type=int, required=True)
        if name == "table5-pilot":
            sp.add_argument("--sessions", type=int, required=True)
        else:
            sp.add_argument("--extra", type=int, default=2)
        sp.add_argument("--budget", type=float, required=True)
        sp.add_argument("--mem-gb", type=float, required=True)
        sp.add_argument("--gpu-gb", type=float, required=True)
        sp.add_argument("--out", required=True)
        sp.set_defaults(fn=cmd_table5_run)
    for name, fn in (("params", cmd_params), ("estimate", cmd_estimate), ("small", cmd_small), ("scale", cmd_scale), ('pilot', cmd_cuda)):
        sp = sub.add_parser(name)
        sp.add_argument("--preset", required=True, choices=sorted(all_presets()))
        sp.add_argument("--out", help="結果 JSON の保存先（リポジトリ内・新規ファイルのみ）")
        sp.set_defaults(fn=fn)
        if name == "estimate":
            sp.add_argument("--sessions", type=int)
        if name == "small":
            sp.add_argument("--seed", type=int, default=0)
            sp.add_argument("--seeds", type=int, default=10)
            sp.add_argument("--no-oracle", action="store_true")
        if name in ('scale','pilot'):
            sp.add_argument('--backend', choices=('cpu','cuda'), default='cpu')
            sp.add_argument('--gpu-gb', type=float, default=5, help='CUDA allocator pool 上限（GiB）')
            sp.add_argument("--seed", type=int, default=0)
            sp.add_argument("--extra", type=int, default=2, help="r0 r1 件に追加して観測する件数")
            sp.add_argument("--budget", type=float, default=600 if name=='pilot' else 1800, help="時間上限（秒）")
            sp.add_argument("--mem-gb", type=float, default=16 if name=='pilot' else 4, help="メモリ上限（GiB, ソフト上限）")
        if name=='pilot':
            sp.add_argument('--sessions',type=int,default=1,help='実寸の証明+検証セッション数（1〜3）')
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
