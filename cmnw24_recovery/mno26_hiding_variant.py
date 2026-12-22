"""chapter §1.2 の ZK/masking sketch を commitment に使った場合の toy 監査。

chapter は ZK 証明の最初のメッセージとして

    w = (I_κ ⊗ A) y_0,  y_0 ← G^{-1}_rand(·)

を置き、応答 z_j = y_j + c·s_j を w + c·t に対する opening として検証する。
この mask を commitment の hiding に流用する自然な候補は次の 2 つである。

1. 単一ベクトル型: t' = (I⊗A)(s_0 + y)
2. ペア型:         (t, w) = ((I⊗A)s_0, (I⊗A)y)

このモジュールは toy で両方を実装し、次の tradeoff を検査する。

- 単一ベクトル型は mask を Z_q 上一様にすれば完全 hiding になるが、
  opening の mask をずらすだけで異なる f に二重 opening できる（binding 破り）。
- ペア型は mask ずらし攻撃には耐えるが、t が決定的なので hiding でない。

full version の実際の randomized commitment は未入手であり、ここで扱うのは
chapter の mask から素直に作れる toy モデルだけである。
"""

from __future__ import annotations

import argparse
import itertools
import json
import platform
import random
import sys
import time
from collections import Counter
from pathlib import Path

from . import binding as B
from .field import is_prime
from .kron import apply_I_kron_M
from .params import Params
from .scheme import commit, open_check


def _params_dict(p: Params) -> dict:
    return {"q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa, "tau": p.tau,
            "ell": p.ell, "delta": p.delta, "beta": p.beta,
            "alpha": p.alpha, "L": p.L, "beta0": p.beta0}


def _IA(p: Params, A, v: list[int]) -> list[int]:
    """(I ⊗ A)·v mod q。"""
    return apply_I_kron_M(A, v, p.q)


def _max_abs(v) -> int:
    return max((abs(int(x)) for x in v), default=0)


def _valid_s_shape(p: Params, s) -> bool:
    if not isinstance(s, (list, tuple)) or len(s) != p.ell + 1:
        return False
    for j, layer in enumerate(s):
        if not isinstance(layer, (list, tuple)) or len(layer) != p.s_len(j):
            return False
        if any(not isinstance(x, int) or isinstance(x, bool) for x in layer):
            return False
    return True


def zero_mask(p: Params) -> list[int]:
    """すべて 0 の mask。決定的 commitment の極端な例。"""
    return [0] * p.s_len(0)


def all_uniform_masks(p: Params):
    """Z_q^{|s_0|} 上の全 mask を列挙する（toy 専用）。"""
    for values in itertools.product(range(p.q), repeat=p.s_len(0)):
        yield list(values)


def all_box_masks(p: Params, bound: int):
    """[-bound, bound]^{|s_0|} 上の全 mask を列挙する（toy 専用）。"""
    if bound < 0:
        raise ValueError("bound は非負")
    for values in itertools.product(range(-bound, bound + 1),
                                    repeat=p.s_len(0)):
        yield list(values)


def make_masked_commitment(p: Params, A, f: list[int],
                           y: list[int]) -> tuple[list[int], list[list[int]]]:
    """単一ベクトル型 t' = (I⊗A)(s_0 + y) と opening を返す。"""
    if len(y) != p.s_len(0):
        raise ValueError(f"|y| = {len(y)} ≠ {p.s_len(0)}")
    _, s = commit(p, A, f)
    t_prime = _IA(p, A, [a + b for a, b in zip(s[0], y)])
    return t_prime, s


def masked_open_check(p: Params, A, t_prime: list[int], f: list[int],
                      s, y: list[int], mask_bound: int) -> bool:
    """単一ベクトル型の opening 検査。"""
    if not _valid_s_shape(p, s):
        return False
    if not isinstance(y, (list, tuple)) or len(y) != p.s_len(0):
        return False
    if any(not isinstance(x, int) or isinstance(x, bool) for x in y):
        return False
    if _max_abs(y) > mask_bound:
        return False
    t = _IA(p, A, list(s[0]))
    if not open_check(p, A, t, f, [list(layer) for layer in s]):
        return False
    return _IA(p, A, [a + b for a, b in zip(s[0], y)]) == [
        x % p.q for x in t_prime]


def pair_commitment(p: Params, A, f: list[int],
                    y: list[int]) -> tuple[tuple[list[int], list[int]], list[list[int]]]:
    """ペア型 ((I⊗A)s_0, (I⊗A)y) と opening を返す。"""
    if len(y) != p.s_len(0):
        raise ValueError(f"|y| = {len(y)} ≠ {p.s_len(0)}")
    t, s = commit(p, A, f)
    w = _IA(p, A, y)
    return (t, w), s


def pair_open_check(p: Params, A, pair, f: list[int], s, y: list[int],
                    mask_bound: int) -> bool:
    """ペア型の opening 検査。"""
    if not isinstance(pair, (list, tuple)) or len(pair) != 2:
        return False
    t, w = pair
    if not _valid_s_shape(p, s):
        return False
    if not isinstance(y, (list, tuple)) or len(y) != p.s_len(0):
        return False
    if any(not isinstance(x, int) or isinstance(x, bool) for x in y):
        return False
    if _max_abs(y) > mask_bound:
        return False
    if not open_check(p, A, t, f, [list(layer) for layer in s]):
        return False
    return [x % p.q for x in w] == _IA(p, A, list(y))


def single_binding_shift_attack(p: Params, A, f0: list[int], f1: list[int],
                                mask_bound: int,
                                y: list[int] | None = None) -> dict:
    """単一ベクトル型に対する mask ずらしの二重 opening。

    y' = y + s_0(f0) - s_0(f1) とすると
    (I⊗A)(s_0(f1) + y') = (I⊗A)(s_0(f0) + y)
    が成り立つ。mask のノルム上限が差を許すなら、f0 と f1 の両方で受理される。
    """
    y0 = zero_mask(p) if y is None else list(y)
    _, s0 = commit(p, A, f0)
    _, s1 = commit(p, A, f1)
    delta = [a - b for a, b in zip(s0[0], s1[0])]
    y1 = [a + d for a, d in zip(y0, delta)]
    t_prime, _ = make_masked_commitment(p, A, f0, y0)
    t_prime1 = _IA(p, A, [a + b for a, b in zip(s1[0], y1)])
    open0 = masked_open_check(p, A, t_prime, f0, s0, y0, mask_bound)
    open1 = masked_open_check(p, A, t_prime, f1, s1, y1, mask_bound)
    return {
        "f0": [x % p.q for x in f0],
        "f1": [x % p.q for x in f1],
        "y0_norm": _max_abs(y0),
        "y1_norm": _max_abs(y1),
        "delta_norm": _max_abs(delta),
        "mask_bound": mask_bound,
        "t_prime0": t_prime,
        "t_prime1": t_prime1,
        "t_equal": t_prime == t_prime1,
        "open0_accepted": open0,
        "open1_accepted": open1,
        "binding_broken": (open0 and open1 and list(f0) != list(f1)
                           and t_prime == t_prime1),
    }


def pair_binding_shift_attack(p: Params, A, f0: list[int], f1: list[int],
                              mask_bound: int,
                              y: list[int] | None = None) -> dict:
    """ペア型に対して同じ mask ずらしを試す。

    t = (I⊗A)s_0 が commitment に含まれるため、f1 では t が一致しない。
    さらに w も mask をずらすと一致しない。したがってこの攻撃は失敗する。
    """
    y0 = zero_mask(p) if y is None else list(y)
    _, s0 = commit(p, A, f0)
    _, s1 = commit(p, A, f1)
    delta = [a - b for a, b in zip(s0[0], s1[0])]
    y1 = [a + d for a, d in zip(y0, delta)]
    pair0, _ = pair_commitment(p, A, f0, y0)
    pair1, _ = pair_commitment(p, A, f1, y1)
    open0 = pair_open_check(p, A, pair0, f0, s0, y0, mask_bound)
    open1 = pair_open_check(p, A, pair0, f1, s1, y1, mask_bound)
    return {
        "f0": [x % p.q for x in f0],
        "f1": [x % p.q for x in f1],
        "y0_norm": _max_abs(y0),
        "y1_norm": _max_abs(y1),
        "delta_norm": _max_abs(delta),
        "mask_bound": mask_bound,
        "pair0_t": pair0[0],
        "pair0_w": pair0[1],
        "pair1_t": pair1[0],
        "pair1_w": pair1[1],
        "t_equal": pair0[0] == pair1[0],
        "w_equal": pair0[1] == pair1[1],
        "open0_accepted": open0,
        "open1_accepted": open1,
        "binding_broken": (open0 and open1 and list(f0) != list(f1)
                           and pair0 == pair1),
    }


def exact_mask_tv(p: Params, A, f0: list[int], f1: list[int], masks):
    """mask の全 support を列挙し、t' の分布の TV 距離を厳密に計算する。

    masks は 1 回だけ走査する iterable。toy の全列挙を想定しており、
    support が大きい場合は呼び出し側で上限を決めること。
    """
    _, s0 = commit(p, A, f0)
    _, s1 = commit(p, A, f1)
    dist0: Counter = Counter()
    dist1: Counter = Counter()
    total = 0
    for y in masks:
        total += 1
        t0 = _IA(p, A, [a + b for a, b in zip(s0[0], y)])
        t1 = _IA(p, A, [a + b for a, b in zip(s1[0], y)])
        dist0[tuple(t0)] += 1
        dist1[tuple(t1)] += 1
    if total == 0:
        raise ValueError("mask の support が空")
    tv = 0.0
    for key in set(dist0) | set(dist1):
        tv += abs(dist0.get(key, 0) / total - dist1.get(key, 0) / total)
    return 0.5 * tv, {
        "total_masks": total,
        "support0": len(dist0),
        "support1": len(dist1),
    }


def assumed_param_audit(p: Params, A, f0: list[int], f1: list[int],
                        mask_bound: int, seed: int = 0,
                        mask_samples: int = 8) -> dict:
    """より大きな仮定パラメータ向けの監査（mask の全列挙を行わない）。

    単一ベクトル型の shift 攻撃は mask の全 support を列挙しなくても構成できる。
    一様 mask の TV=0 は、`t' = (I⊗A)(s_0 + y)` で y を Z_q^{|s_0|} 上一様に
    取ると、f0 と f1 の分布が `(I⊗A)(s_0(f0) - s_0(f1))` の平行移動で移り合い、
    一様分布が平行移動で不変であることから厳密に従う。ここではその平行移動関係を
    有限個の乱数 sample で機械的に確認し、全列挙はしない。
    """
    if mask_bound < 1:
        raise ValueError("mask_bound は 1 以上")
    rng = random.Random(seed)
    s0_len = p.s_len(0)
    y_span = mask_bound // 2
    y_random = [rng.randint(-y_span, y_span) for _ in range(s0_len)]
    zero_attack = single_binding_shift_attack(p, A, f0, f1, mask_bound)
    random_attack = single_binding_shift_attack(
        p, A, f0, f1, mask_bound, y=y_random)
    _, s0 = commit(p, A, f0)
    _, s1 = commit(p, A, f1)
    delta = [a - b for a, b in zip(s0[0], s1[0])]
    sample_results = []
    for _ in range(mask_samples):
        y = [rng.randrange(p.q) for _ in range(s0_len)]
        t_f0, _ = make_masked_commitment(p, A, f0, y)
        y_shift = [(a + b) % p.q for a, b in zip(y, delta)]
        t_f1, _ = make_masked_commitment(p, A, f1, y_shift)
        sample_results.append(t_f0 == t_f1)
    pair_attack = pair_binding_shift_attack(p, A, f0, f1, mask_bound)
    pair_t0 = _IA(p, A, s0[0])
    pair_t1 = _IA(p, A, s1[0])
    return {
        "status": "assumed_param_natural_mask_dichotomy",
        "params": _params_dict(p),
        "messages": {
            "f0": [x % p.q for x in f0],
            "f1": [x % p.q for x in f1],
        },
        "mask_bound": mask_bound,
        "mask_enumeration": False,
        "single_vector": {
            "formula": "t' = (I⊗A)(s_0 + y)",
            "zero_mask_attack": zero_attack,
            "random_mask_attack": random_attack,
            "binding_broken": (zero_attack["binding_broken"]
                               and random_attack["binding_broken"]),
        },
        "uniform_mask_shift_invariance": {
            "argument": (
                "t'(f0, y) = t'(f1, y + s_0(f0) - s_0(f1))。y の全空間一様分布は"
                "平行移動で不変なので、単一ベクトル型は一様 mask で TV=0 になる。"
            ),
            "samples": mask_samples,
            "all_samples_equal": all(sample_results),
            "sample_results": sample_results,
        },
        "pair": {
            "formula": "(t, w) = ((I⊗A)s_0, (I⊗A)y)",
            "hiding": pair_t0 == pair_t1,
            "distinguishing": pair_t0 != pair_t1,
            "shift_attack": pair_attack,
        },
        "caveats": [
            "パラメータは実験用の仮定値であり、MNO26 full version の実際のパラメータではない。",
            "これは chapter の mask から素直に作れる単一ベクトル型/ペア型の仮定モデルであり、full version の randomized commitment そのものではない。",
            "仮定パラメータでは mask の全列挙が不可能なため、box mask の厳密な TV は計算していない（一様 mask の TV=0 は平行移動不変性による）。",
            "full version が mask を hash/CRS/lossy key などで bind している場合、この攻撃はそのまま適用できない。",
        ],
    }


def dichotomy_audit(p: Params, A, f0: list[int], f1: list[int],
                    mask_bound: int) -> dict:
    """単一ベクトル型とペア型の hiding/binding をまとめて監査する。"""
    tv_uniform, uniform_info = exact_mask_tv(
        p, A, f0, f1, all_uniform_masks(p))
    tv_box, box_info = exact_mask_tv(
        p, A, f0, f1, all_box_masks(p, mask_bound))
    single = single_binding_shift_attack(p, A, f0, f1, mask_bound)
    pair = pair_binding_shift_attack(p, A, f0, f1, mask_bound)
    _, s0 = commit(p, A, f0)
    _, s1 = commit(p, A, f1)
    pair_t0 = _IA(p, A, s0[0])
    pair_t1 = _IA(p, A, s1[0])
    return {
        "status": "natural_mask_dichotomy",
        "params": _params_dict(p),
        "messages": {
            "f0": [x % p.q for x in f0],
            "f1": [x % p.q for x in f1],
        },
        "mask_bound": mask_bound,
        "single_vector": {
            "formula": "t' = (I⊗A)(s_0 + y)",
            "hiding_uniform_mask": tv_uniform == 0.0,
            "hiding_uniform_mask_tv": tv_uniform,
            "hiding_uniform_mask_info": uniform_info,
            "hiding_box_mask_tv": tv_box,
            "hiding_box_mask_info": box_info,
            "binding_broken": single["binding_broken"],
            "binding_attack": single,
        },
        "pair": {
            "formula": "(t, w) = ((I⊗A)s_0, (I⊗A)y)",
            "hiding": pair_t0 == pair_t1,
            "distinguishing": pair_t0 != pair_t1,
            "t0": pair_t0,
            "t1": pair_t1,
            "shift_attack": pair,
        },
        "caveats": [
            "これは chapter の ZK mask から素直に作れる toy モデルであり、full version の randomized commitment そのものではない。",
            "単一ベクトル型の binding 破りは、mask のノルム上限が s_0 の差を許す場合に成立する。",
            "ペア型は t が決定的なので、異なる f の t が異なれば hiding でない。",
            "full version が hash/CRS/lossy key などで mask を bind している場合、この攻撃はそのまま適用できない。",
            "random.Random ではなく全列挙で TV を計算しているが、パラメータは toy のみ。",
        ],
    }


def preset_params() -> Params:
    return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_hiding_variant",
        description="chapter の mask を commitment に使った場合の toy 監査",
    )
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--n", type=int, default=1)
    ap.add_argument("--r", type=int, default=2)
    ap.add_argument("--kappa", type=int, default=1)
    ap.add_argument("--tau", type=int, default=1)
    ap.add_argument("--ell", type=int, default=2)
    ap.add_argument("--delta", type=int, default=2)
    ap.add_argument("--beta", type=int, default=1)
    ap.add_argument("--mask-bound", type=int, default=1)
    ap.add_argument("--mode", choices=("toy", "assumed"), default="toy")
    ap.add_argument("--setup-seed", type=int, default=0)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    if not is_prime(args.q):
        ap.error("q は素数")
    p = Params(q=args.q, n=args.n, r=args.r, kappa=args.kappa,
               tau=args.tau, ell=args.ell, delta=args.delta, beta=args.beta)
    A = B.random_setup(p, args.setup_seed).A_list()
    f0 = [0] * p.L
    f1 = [0] * p.L
    f1[0] = 1
    started = time.perf_counter()
    if args.mode == "toy":
        result = dichotomy_audit(p, A, f0, f1, args.mask_bound)
    else:
        result = assumed_param_audit(p, A, f0, f1, args.mask_bound,
                                     seed=args.setup_seed)
    result["runtime"] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "elapsed_seconds": round(time.perf_counter() - started, 6),
        "setup_seed": args.setup_seed,
    }
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n",
                            encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
