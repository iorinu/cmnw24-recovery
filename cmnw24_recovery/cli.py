"""コマンドラインの入口。

例:
  uv run --offline python -m cmnw24_recovery.cli dims --preset tiny
  uv run --offline python -m cmnw24_recovery.cli estimate --preset L15-r32-a3
  uv run --offline python -m cmnw24_recovery.cli small --preset tiny --seeds 20 --out results/small_tiny.json
  uv run --offline python -m cmnw24_recovery.cli scale --preset L15-r32-a3 --budget 900 --out results/scale_L15_r32_a3.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .cost import estimate, human_bytes
from .experiments import presets, run_scale, run_small
from .field import is_prime, prev_prime
from .params import Params, paper_dimension_findings


def build_params(a) -> Params:
    if a.preset:
        return presets()[a.preset]
    q = prev_prime(2**a.q_bits) if a.q_bits else a.q
    if not is_prime(q):
        sys.exit(f"q={q} は素数でない")
    delta = 2**a.log_delta if a.log_delta else a.delta
    return Params(q=q, n=a.n, r=a.r, kappa=a.kappa, tau=a.tau, ell=a.ell, delta=delta)


def add_param_args(sp):
    sp.add_argument("--preset", choices=sorted(presets()), help="プリセット名（指定時は個別指定を無視）")
    sp.add_argument("--q", type=int, default=257)
    sp.add_argument("--q-bits", type=int, help="q = 2^bits 未満の最大素数")
    sp.add_argument("--n", type=int, default=1)
    sp.add_argument("--r", type=int, default=2)
    sp.add_argument("--kappa", type=int, default=1)
    sp.add_argument("--tau", type=int, default=1)
    sp.add_argument("--ell", type=int, default=2)
    sp.add_argument("--delta", type=int, default=2)
    sp.add_argument("--log-delta", type=int, help="δ = 2^k")


def save(obj, path):
    if path:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=str))
        print(f"saved: {path}")


def cmd_dims(a):
    p = build_params(a)
    print(json.dumps({"params": p.__dict__ | {"alpha": p.alpha}, "dims": p.dims(),
                      "paper_dimension_findings": paper_dimension_findings(p),
                      "proof_bits_sec53": p.proof_bits_formula()}, ensure_ascii=False, indent=1, default=str))


def cmd_estimate(a):
    p = build_params(a)
    e = estimate(p, a.sessions)
    pr = e["params"]
    print(f"L = r^(ℓ+1)κnτ = {pr['L']} (2^{pr['log2_L']:.2f}), α={pr['alpha']}, q≈2^{pr['q_bits']}")
    print(f"未知数 |ω| = {e['witness_sizes']['unknowns_total']}  (|s_j| = {e['witness_sizes']['s']}, |f| = {pr['L']})")
    print(f"必要セッション数の計数下界 r^ℓ = {e['sessions_lower_bound']}")
    print(f"1 トランスクリプトの成分数 {e['transcript_entries']}, §5.3 の証明サイズ式 {e['proof_bits_sec53']/8/1024:.1f} KB")
    print(f"‖y_ℓ‖ 上限 (rκ)^ℓβ = 2^{e['max_norm_y_ell'].bit_length()-1}…, < q/2: {e['norm_fits_q_half']}")
    for L in e["structured_layers"]:
        print(f"  層 j={L['j']}: 設計行列 {L['design_cols']} 列 + 右辺 {L['rhs_cols']} 列, 掃き出し ≈ {L['elim_ops']:.2e} 回, "
              f"メモリ ≈ {human_bytes(L['memory_bytes'])}")
    print(f"証明者 ≈ {e['prover_ops_total']:.2e} 回（{e['sessions_assumed']} セッション）")
    dm = e["dense_full_model"]
    print(f"参考: 密な完全線形モデル {dm['rows']} × {dm['cols']} = {dm['entries']:.2e} 成分, メモリ ≈ {human_bytes(dm['memory_bytes'])}, "
          f"掃き出し ≈ {dm['elim_ops']:.2e} 回（作らない）")
    save(e, a.out)


def cmd_small(a):
    p = build_params(a)
    ms = [int(x) for x in a.ms.split(",")]
    res = run_small(p, list(range(a.seed, a.seed + a.seeds)), ms)
    print(f"params: {res['params']}")
    print("m | full f (min/med/max) | full s_ℓ | y-only f | y-only s_ℓ | 構造化で復元 | 復元値=正解 | full で f 一意")
    for g in res["aggregate"]:
        fmt = lambda t: f"{t[0]}/{t[1]}/{t[2]} of {t[3]}"  # noqa: E731
        print(f"{g['m']:>3} | {fmt(g['full_f'])} | {fmt(g['full_s_ell'])} | {fmt(g['y_only_f'])} | {fmt(g['y_only_s_ell'])} | "
              f"{g['recovered_fraction']:.2f} | {g['all_recovered_match_truth']} | {g['full_model_unique_f_fraction']:.2f}")
    print(f"構造化復元でフルランクに達した件数（シードごと）: {res['first_full_at']}")
    save(res, a.out)


def cmd_scale(a):
    p = build_params(a)
    e = estimate(p)
    print(f"[見積もり] L={e['params']['L']}, 下界 {e['sessions_lower_bound']} セッション, "
          f"掃き出し ≈ {e['structured_elim_ops_total']:.2e} 回, 予算 {a.budget}s")
    res = run_scale(p, a.seed, a.extra, a.budget, deficient_check=not a.no_deficient)
    if res.get("completed"):
        r = res["recovery"]
        print(f"sessions={res['sessions']} status={r['status']} checks={r['checks']} rejected={len(r['rejected'])}")
        for L in r["layers"]:
            print(f"  s_{L['j']}: rank {L['rank']}/{L['full_rank']} first_full_at={L['first_full_at']}")
        print(f"  正解との一致: {res['truth']}")
        print(f"  時間: sessions {res['seconds_sessions']:.1f}s, recover {r['seconds']}")
        if "deficient_run" in res:
            d = res["deficient_run"]
            print(f"  {d['sessions']} 件のみ: status={d['status']} witness_returned={d['witness_returned']} "
                  f"s_ℓ rank {d['layers'][-1]['rank']}/{d['layers'][-1]['full_rank']} 部分一致 {d['partial_truth']}")
    else:
        print(res["note"])
    print(f"合計 {res['seconds_total']:.1f}s")
    save(res, a.out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cmnw24_recovery", description="CMNW24 §5.1 基本方式の反復観測による witness 復元実験")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("dims", cmd_dims), ("estimate", cmd_estimate), ("small", cmd_small), ("scale", cmd_scale)):
        sp = sub.add_parser(name)
        add_param_args(sp)
        sp.add_argument("--out", help="結果を JSON で保存するパス（このディレクトリ内）")
        sp.set_defaults(fn=fn)
        if name == "estimate":
            sp.add_argument("--sessions", type=int)
        if name == "small":
            sp.add_argument("--seed", type=int, default=0)
            sp.add_argument("--seeds", type=int, default=10)
            sp.add_argument("--ms", default="1,2,3,4,5,6,8,10,12,16,24,32")
        if name == "scale":
            sp.add_argument("--seed", type=int, default=0)
            sp.add_argument("--extra", type=int, default=64, help="r^ℓ に追加して観測するセッション数")
            sp.add_argument("--budget", type=float, default=900, help="時間予算（秒）。超えたら未達として記録")
            sp.add_argument("--no-deficient", action="store_true", help="r^ℓ−1 件でのランク不足確認を省く")
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
