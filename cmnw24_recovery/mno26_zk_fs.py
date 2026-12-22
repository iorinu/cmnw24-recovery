"""MNO26 §1.2 の mask chain に [BTT22] 型 rejection sampling と
Fiat–Shamir-with-aborts (FSwA) を適用する toy 監査。

公開 chapter §1.2 は、一様 h から

    y_l     <- G^{-1}_rand(h)
    y_{j-1} <- G^{-1}_rand((I ⊗ A) y_j)
    w       := (I_κ ⊗ A) y_0

を作り、短い challenge c に対して z_j := y_j + c s_j を返し、
[BTT22] の generalized rejection sampling で witness を隠し、
最後に z_j を明示送信せず CMNW24 の opening proof で簡潔化する、とだけ説明する。

このモジュールは full version の実装ではない。次の toy 候補を実装する:

- outer: 式(2)の mask chain と、[BTT22] Lemma 6 の RejSamp と同じ形の
  acceptance probability `min(1, rho_sigma(z) / (M * rho_sigma(y)))`。
  M は論文のパラメータ導出ではなく、toy の調整値として与える。
- inner: commitment `w + c t` の短い preimage z_0 の知識を、
  Fiat–Shamir-with-aborts の Sigma protocol で示す toy 版。
  応答 u は送るが z_0 は送らない。これにより z_1..z_l の明示送信を避け、
  証明サイズが層数 ℓ に依存しにくいことを確認する。
- compressed: proof = (w, W, u)。verifier は c = H(stmt, w)、
  c' = H(w + c t, W) を再計算し、(I⊗A)u = W + c'(w + c t) を検査する。
  これは CMNW24 の compressed opening proof そのものではなく、
  「短い preimage の知識を FSwA で示す」toy 代替である。

乱数は再現用の random.Random で暗号用ではない。統計的距離の証明でもない。
"""

from __future__ import annotations

import argparse
import bisect
import hashlib
import itertools
import json
import math
import platform
import random
import statistics
import sys
import time
from dataclasses import replace
from pathlib import Path

from .binding import random_setup, write_new_json
from .kron import apply_I_kron_M, gadget
from .mno26_zk_mask import sample_mask_chain
from .params import Params
from .randomized_commitment import BlockGaussianSampler, randomized_commit
from .scheme import Statement, Witness, commit, evaluate, open_check, univariate_points

MAX_EXACT_STATES = 2_000_000


def _IA(p: Params, A, v: list[int]) -> list[int]:
    return apply_I_kron_M(A, v, p.q)


def _norm2(v) -> float:
    return float(sum(int(x) * int(x) for x in v))


def _max_abs(v) -> int:
    return max((abs(int(x)) for x in v), default=0)


def _params_dict(p: Params) -> dict:
    return {
        "q": p.q,
        "n": p.n,
        "r": p.r,
        "kappa": p.kappa,
        "tau": p.tau,
        "ell": p.ell,
        "delta": p.delta,
        "beta": p.beta,
        "alpha": p.alpha,
        "L": p.L,
        "gadget_layout": p.gadget_layout,
    }


def _json_bytes(value) -> bytes:
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def _digest(*parts) -> bytes:
    h = hashlib.sha256()
    for part in parts:
        h.update(_json_bytes(part))
        h.update(b"|")
    return h.digest()


def _hash_int(*parts, bits: int) -> int:
    if type(bits) is not int or bits < 1 or bits > 64:
        raise ValueError("bits は 1..64 の整数")
    raw = _digest(*parts)
    return int.from_bytes(raw[:8], "little") % (1 << bits)


class Sha256Oracle:
    """具象監査用の hash oracle。program はできない。"""

    name = "sha256"

    def query(self, *parts, bits: int) -> int:
        return _hash_int(*parts, bits=bits)

    def program(self, *parts, bits: int, value: int) -> None:
        raise RuntimeError("Sha256Oracle は program できない")


class ProgrammableOracle:
    """ROM シミュレータ用の toy oracle。同じ入力には同じ出力を返す。"""

    name = "programmable_sha256"

    def __init__(self) -> None:
        self._table: dict[bytes, int] = {}

    def _key(self, parts, bits: int) -> bytes:
        return _json_bytes({"parts": list(parts), "bits": bits})

    def query(self, *parts, bits: int) -> int:
        key = self._key(parts, bits)
        if key not in self._table:
            self._table[key] = _hash_int(*parts, bits=bits)
        return self._table[key]

    def program(self, *parts, bits: int, value: int) -> None:
        if type(value) is not int:
            raise ValueError("program する値は整数")
        self._table[self._key(parts, bits)] = value % (1 << bits)


def _statement_dict(p: Params, stmt: Statement) -> dict:
    return {
        "params": _params_dict(p),
        "statement": {"A": stmt.A, "t": stmt.t, "X": stmt.X, "u": stmt.u},
    }


def outer_challenge(oracle, p: Params, stmt: Statement, w: list[int],
                    bits: int) -> int:
    return oracle.query("outer", _statement_dict(p, stmt), w, bits=bits)


def inner_challenge(oracle, t_prime: list[int], W: list[int], bits: int) -> int:
    return oracle.query("inner", t_prime, W, bits=bits)


# ---- 離散 Gaussian ----

def sample_discrete_gaussian_int(sigma: float, rng: random.Random,
                                 tail: float = 12.0,
                                 exact_limit: float = 256.0) -> int:
    """Z 上の離散 Gaussian から 1 個サンプルする。

    sigma が小さいときは [-ceil(tail*sigma), ceil(tail*sigma)] を厳密に列挙する。
    sigma が大きいときは連続 Gaussian を丸める近似を使う（toy 監査用）。
    """
    if not (sigma > 0.0 and math.isfinite(sigma)):
        raise ValueError("sigma は正の有限値")
    if sigma <= exact_limit:
        B = max(1, int(math.ceil(tail * sigma)))
        weights = [math.exp(-math.pi * (x / sigma) ** 2)
                   for x in range(-B, B + 1)]
        total = math.fsum(weights)
        target = rng.random() * total
        acc = 0.0
        for x, wt in zip(range(-B, B + 1), weights):
            acc += wt
            if target <= acc:
                return x
        return B
    return int(round(rng.gauss(0.0, sigma)))


def sample_gaussian_vector(dim: int, sigma: float, rng: random.Random,
                           *, tail: float = 12.0,
                           exact_limit: float = 256.0) -> list[int]:
    if type(dim) is not int or dim < 1:
        raise ValueError("dim は 1 以上")
    return [sample_discrete_gaussian_int(sigma, rng, tail=tail,
                                         exact_limit=exact_limit)
            for _ in range(dim)]


# ---- [BTT22] generalized rejection sampling ----

def btt22_M_from_alpha(alpha_rs: float, t_rs: float) -> float:
    """[BTT22] Lemma 6 の M = exp(pi/alpha^2 + pi t/alpha)。"""
    if not (alpha_rs > 0.0 and math.isfinite(alpha_rs)):
        raise ValueError("alpha_rs は正の有限値")
    if not (t_rs >= 0.0 and math.isfinite(t_rs)):
        raise ValueError("t_rs は 0 以上の有限値")
    return math.exp(math.pi / (alpha_rs ** 2) + math.pi * t_rs / alpha_rs)


def btt22_accept_probability_from_y(y: list[int], shift: list[int],
                                    sigma: float, M: float) -> float:
    """[BTT22] RejSamp の受理確率 min(1, rho(z)/(M rho(y))), z=y+shift。"""
    if not (sigma > 0.0 and math.isfinite(sigma)):
        raise ValueError("sigma は正の有限値")
    if not (M >= 1.0 and math.isfinite(M)):
        raise ValueError("M は 1 以上の有限値")
    if len(y) != len(shift):
        raise ValueError("y と shift の長さが違う")
    # log(rho(z)/rho(y)) = -pi (||y+shift||^2 - ||y||^2) / sigma^2
    #                    = -pi (2<y,shift> + ||shift||^2) / sigma^2
    inner = sum(int(a) * int(b) for a, b in zip(y, shift))
    log_ratio = -math.pi * (2.0 * inner + _norm2(shift)) / (sigma * sigma)
    log_acc = log_ratio - math.log(M)
    if log_acc >= 0.0:
        return 1.0
    if log_acc < -745.0:
        return 0.0
    return math.exp(log_acc)


def btt22_accept_probability_layers(y: list[list[int]], s: list[list[int]],
                                    c: int, sigma: float,
                                    M: float) -> float:
    """全層の joint acceptance probability（各層に同じ M を使う）。"""
    if type(c) is not int or c < 0:
        raise ValueError("challenge c は 0 以上の整数")
    if len(y) != len(s):
        raise ValueError("層数が違う")
    log_acc = 0.0
    for yj, sj in zip(y, s):
        shift = [c * x for x in sj]
        inner = sum(int(a) * int(b) for a, b in zip(yj, shift))
        log_ratio = -math.pi * (2.0 * inner + _norm2(shift)) / (sigma * sigma)
        log_acc += log_ratio - math.log(M)
        if log_acc < -745.0:
            return 0.0
    if log_acc >= 0.0:
        return 1.0
    return math.exp(log_acc)


# ---- outer mask chain with rejection ----

def _outer_coset(p: Params, A, chain: dict) -> list[int]:
    """y_0 が従う coset の代表 u_0 を返す（G y_0 = u_0）。"""
    if p.ell == 0:
        return list(chain["h"])
    return _IA(p, A, chain["y"][1])


def sample_masked_chain_btt22(p: Params, A, t: list[int], s: list[list[int]],
                              sigma: float, rng: random.Random, *,
                              M: float,
                              sampler: BlockGaussianSampler | None = None,
                              challenge_bits: int = 1,
                              oracle=None,
                              stmt: Statement | None = None,
                              mode: str = "bottom",
                              max_attempts: int = 100_000) -> dict:
    """式(2)の mask chain に [BTT22] 型 rejection を適用する。

    mode="bottom": z_0 だけを検査する（compressed proof 用）。
    mode="all":    全層 z_j を検査する（explicit z_j 比較用）。
    """
    if mode not in ("bottom", "all"):
        raise ValueError("mode は bottom か all")
    if not (M >= 1.0 and math.isfinite(M)):
        raise ValueError("M は 1 以上の有限値")
    if oracle is None:
        oracle = Sha256Oracle()
    if stmt is None:
        raise ValueError("stmt が必要")
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    for attempt in range(1, max_attempts + 1):
        chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
        w = chain["w"]
        c = outer_challenge(oracle, p, stmt, w, challenge_bits)
        y = chain["y"]
        z = [[yy + c * ss for yy, ss in zip(y[j], s[j])]
             for j in range(p.ell + 1)]
        if mode == "bottom":
            acc = btt22_accept_probability_from_y(
                y[0], [c * x for x in s[0]], sigma, M)
        else:
            acc = btt22_accept_probability_layers(y, s, c, sigma, M)
        if rng.random() <= acc:
            return {
                "h": chain["h"], "y": y, "z": z, "w": w,
                "c": c, "attempts": attempt,
                "acceptance_probability": acc,
            }
    raise RuntimeError("max_attempts 内に BTT22 で受理されなかった")


def simulate_masked_chain(p: Params, A, sigma: float, rng: random.Random, *,
                          sampler: BlockGaussianSampler | None = None) -> dict:
    """witness を使わない mask chain simulator（RejSamp の SimRS に対応）。"""
    if sampler is None:
        sampler = BlockGaussianSampler(p, sigma)
    chain = sample_mask_chain(p, A, sigma, rng, sampler=sampler)
    return {"h": chain["h"], "y": chain["y"], "w": chain["w"]}


# ---- inner FSwA proof of knowledge of a short preimage ----

def _inner_M_bound(dim: int, sigma: float, shift_norm2: float,
                   mask_bound: int) -> float:
    """box ||r||_inf <= mask_bound 上の max rho(u)/rho(r) の安全上界。

    shift = c' z_0。u = r + shift。
    log ratio = -pi (2<r,shift> + ||shift||^2)/sigma^2。
    <r,shift> >= -mask_bound * ||shift||_1 なので、
    M = exp(pi (2 mask_bound ||shift||_1 + ||shift||^2)/sigma^2)。
    """
    shift_norm1 = math.sqrt(dim * shift_norm2)
    exponent = math.pi * (2.0 * mask_bound * shift_norm1 + shift_norm2) / (sigma * sigma)
    if exponent > 700.0:
        return math.inf
    return math.exp(exponent)


def fs_abort_prove_linear(p: Params, A, t_prime: list[int],
                          witness: list[int], sigma: float,
                          rng: random.Random, *,
                          oracle=None,
                          challenge_bits: int = 1,
                          M: float | None = None,
                          norm_bound: int | None = None,
                          mask_tail: float = 12.0,
                          max_attempts: int = 200_000) -> dict:
    """(I⊗A)z = t' を満たす短い z の知識を FSwA で示す toy prover。

    proof は (W, u)。c' は H(t', W) から再計算する。
    """
    if oracle is None:
        oracle = Sha256Oracle()
    if len(witness) != p.s_len(0):
        raise ValueError("witness の長さが s_0 と違う")
    if len(t_prime) != p.dims()["t"]:
        raise ValueError("t' の長さが t と違う")
    if norm_bound is None:
        norm_bound = max(1, int(math.ceil(4.0 * sigma)))
    if type(norm_bound) is not int or norm_bound < 0:
        raise ValueError("norm_bound は 0 以上の整数")
    dim = len(witness)
    if M is None:
        M = _inner_M_bound(dim, sigma, _norm2(witness),
                           max(1, int(math.ceil(mask_tail * sigma))))
    if not (M >= 1.0):
        raise ValueError("M は 1 以上")
    for attempt in range(1, max_attempts + 1):
        r = sample_gaussian_vector(dim, sigma, rng, tail=mask_tail)
        W = _IA(p, A, r)
        c = inner_challenge(oracle, t_prime, W, challenge_bits)
        u = [rr + c * zz for rr, zz in zip(r, witness)]
        if _max_abs(u) > norm_bound:
            continue
        acc = btt22_accept_probability_from_y(
            r, [c * z for z in witness], sigma, M)
        if rng.random() <= acc:
            return {"W": W, "u": u, "attempts": attempt,
                    "acceptance_probability": acc}
    raise RuntimeError("max_attempts 内に inner FSwA で受理されなかった")


def fs_abort_verify_linear(p: Params, A, t_prime: list[int], proof: dict, *,
                           oracle=None,
                           challenge_bits: int = 1,
                           norm_bound: int | None = None) -> tuple[bool, str]:
    if oracle is None:
        oracle = Sha256Oracle()
    if not isinstance(proof, dict) or "W" not in proof or "u" not in proof:
        return False, "proof shape"
    W, u = proof["W"], proof["u"]
    if len(W) != p.dims()["t"] or len(u) != p.s_len(0):
        return False, "proof length"
    if any(type(x) is not int for x in W + u):
        return False, "proof not integer"
    c = inner_challenge(oracle, t_prime, W, challenge_bits)
    lhs = _IA(p, A, u)
    rhs = [(W[i] + c * t_prime[i]) % p.q for i in range(len(W))]
    if lhs != rhs:
        return False, "(I⊗A)u ≠ W + c t'"
    if norm_bound is not None and _max_abs(u) > norm_bound:
        return False, "norm(u) exceeds"
    return True, "accepted"


# ---- compressed proof ----

def compressed_prove(p: Params, A, stmt: Statement, wit: Witness,
                     sigma_outer: float, sigma_inner: float,
                     rng: random.Random, *,
                     M_outer: float,
                     M_inner: float | None = None,
                     challenge_bits: int = 1,
                     inner_norm_bound: int | None = None,
                     oracle=None,
                     max_attempts: int = 100_000) -> dict:
    """w + c t の短い preimage の知識を、z_j を送らずに示す toy proof。"""
    if oracle is None:
        oracle = Sha256Oracle()
    if len(wit.s) != p.ell + 1:
        raise ValueError("witness の層数が違う")
    outer = sample_masked_chain_btt22(
        p, A, stmt.t, wit.s, sigma_outer, rng,
        M=M_outer, challenge_bits=challenge_bits, oracle=oracle,
        stmt=stmt, mode="bottom", max_attempts=max_attempts)
    w, c, z0 = outer["w"], outer["c"], outer["z"][0]
    t_prime = [(w[i] + c * stmt.t[i]) % p.q for i in range(len(w))]
    inner = fs_abort_prove_linear(
        p, A, t_prime, z0, sigma_inner, rng,
        oracle=oracle, challenge_bits=challenge_bits,
        M=M_inner, norm_bound=inner_norm_bound,
        max_attempts=max_attempts)
    return {
        "w": w,
        "inner": {"W": inner["W"], "u": inner["u"]},
        "outer_attempts": outer["attempts"],
        "inner_attempts": inner["attempts"],
        "outer_acceptance_probability": outer["acceptance_probability"],
        "inner_acceptance_probability": inner["acceptance_probability"],
        "c": c,
        "t_prime": t_prime,
        "z0": z0,
        # 監査用。公開 proof には含めない。
        "z_layers_audit_only": outer["z"],
    }


def compressed_verify(p: Params, A, stmt: Statement, proof: dict, *,
                      challenge_bits: int = 1,
                      inner_norm_bound: int | None = None,
                      oracle=None) -> tuple[bool, str]:
    if oracle is None:
        oracle = Sha256Oracle()
    if not isinstance(proof, dict) or "w" not in proof or "inner" not in proof:
        return False, "proof shape"
    w = proof["w"]
    if len(w) != p.dims()["t"] or any(type(x) is not int for x in w):
        return False, "w shape"
    c = outer_challenge(oracle, p, stmt, w, challenge_bits)
    t_prime = [(w[i] + c * stmt.t[i]) % p.q for i in range(len(w))]
    ok, reason = fs_abort_verify_linear(
        p, A, t_prime, proof["inner"], oracle=oracle,
        challenge_bits=challenge_bits, norm_bound=inner_norm_bound)
    if not ok:
        return False, reason
    return True, "accepted"


def compressed_simulate(p: Params, A, stmt: Statement,
                        sigma_outer: float, sigma_inner: float,
                        rng: random.Random, *,
                        challenge_bits: int = 1,
                        inner_norm_bound: int | None = None,
                        oracle: ProgrammableOracle | None = None,
                        max_attempts: int = 100_000) -> dict:
    """witness を使わない ROM simulator。

    outer は mask chain から w を作り、inner は target Gaussian から u を
    サンプルして W = (I⊗A)u - c' t' とし、H(t', W) = c' を program する。
    """
    if oracle is None:
        oracle = ProgrammableOracle()
    chain = sample_mask_chain(p, A, sigma_outer, rng)
    w = chain["w"]
    c = outer_challenge(oracle, p, stmt, w, challenge_bits)
    t_prime = [(w[i] + c * stmt.t[i]) % p.q for i in range(len(w))]
    dim = p.s_len(0)
    if inner_norm_bound is None:
        inner_norm_bound = max(1, int(math.ceil(4.0 * sigma_inner)))
    for attempt in range(1, max_attempts + 1):
        u = sample_gaussian_vector(dim, sigma_inner, rng)
        if _max_abs(u) > inner_norm_bound:
            continue
        c_inner = rng.randrange(1 << challenge_bits)
        Au = _IA(p, A, u)
        W = [(Au[i] - c_inner * t_prime[i]) % p.q
             for i in range(len(t_prime))]
        oracle.program("inner", t_prime, W, bits=challenge_bits, value=c_inner)
        return {
            "w": w,
            "inner": {"W": W, "u": u},
            "c": c,
            "t_prime": t_prime,
            "simulation_attempts": attempt,
        }
    raise RuntimeError("simulator の max_attempts 超過")


# ---- proof size ----

def _bits_for_signed(values: list[int]) -> int:
    """符号付き整数の素朴なエンコード長（符号 1 bit + 絶対値）。"""
    if not values:
        return 0
    m = max(abs(int(x)) for x in values)
    return 1 + max(0, int(math.ceil(math.log2(m + 1)))) if m else 1


def compressed_proof_bits(p: Params, proof: dict, q_bits: float | None = None) -> int:
    if q_bits is None:
        q_bits = math.log2(p.q)
    w_bits = len(proof["w"]) * int(math.ceil(q_bits))
    W_bits = len(proof["inner"]["W"]) * int(math.ceil(q_bits))
    u_bits = _bits_for_signed(proof["inner"]["u"]) * len(proof["inner"]["u"])
    return w_bits + W_bits + u_bits


def explicit_proof_bits(p: Params, z: list[list[int]], w: list[int],
                        q_bits: float | None = None) -> int:
    if q_bits is None:
        q_bits = math.log2(p.q)
    total = len(w) * int(math.ceil(q_bits))
    for layer in z:
        total += _bits_for_signed(layer) * len(layer)
    return total


# ---- exact block acceptance TV (alpha=1 toy) ----

def _block_support(sampler: BlockGaussianSampler, u: int):
    """1 ブロックの coset 上で、整数 lift を含む全支持を列挙する。"""
    q, alpha = sampler.p.q, sampler.p.alpha
    pw = [pow(sampler.p.delta, a, q) for a in range(alpha)]
    residues_list, _ = sampler.by_u[u]
    for residues in residues_list:
        ys_lists = [sampler.lifts[r][0] for r in residues]
        for y in itertools.product(*ys_lists):
            yield list(y), residues, pw


def _block_state_count(sampler: BlockGaussianSampler, u: int) -> int:
    residues_list, _ = sampler.by_u[u]
    return sum(
        math.prod(len(sampler.lifts[r][0]) for r in residues)
        for residues in residues_list
    )


def exact_block_acceptance_tv(sampler: BlockGaussianSampler, u: int,
                              shift: list[int], sigma: float,
                              M: float) -> dict:
    """1 ブロックの BTT22 RejSamp 後分布と target coset Gaussian の exact TV。

    y は coset u の条件付き Gaussian（提案分布）、z = y + shift は coset
    u' = u + g·shift の Gaussian（target）と比較する。BTT22 Lemma 6 は同じ
    coset 上の center 0 と center v を比べるが、ここでは shift が coset を
    変えるため、coset 正規化定数 sampler.totals[u] を含めた ratio を使う。
    lift は sampler の打ち切り範囲に従う。
    """
    alph = sampler.p.alpha
    if len(shift) != alph:
        raise ValueError("shift の長さが alpha と違う")
    if not (M >= 1.0 and math.isfinite(M)):
        raise ValueError("M は 1 以上の有限値")
    q = sampler.p.q
    pw = [pow(sampler.p.delta, a, q) for a in range(alph)]
    u = u % q
    u_target = (u + sum(pw[a] * int(shift[a]) for a in range(alph))) % q
    states = _block_state_count(sampler, u) + _block_state_count(sampler, u_target)
    if states > MAX_EXACT_STATES:
        raise ValueError(
            f"exact block 列挙状態数 {states} が上限 {MAX_EXACT_STATES} を超える"
        )
    target: dict[tuple[int, ...], float] = {}
    for z, _, _ in _block_support(sampler, u_target):
        target[tuple(z)] = math.exp(
            -math.pi * _norm2(z) / (sigma * sigma)
        ) / sampler.totals[u_target]
    target_total = sum(target.values())
    proposal_total = 0.0
    accepted: dict[tuple[int, ...], float] = {}
    rows = 0
    for y, _, _ in _block_support(sampler, u):
        py = math.exp(-math.pi * _norm2(y) / (sigma * sigma)) / sampler.totals[u]
        z = tuple(yy + ss for yy, ss in zip(y, shift))
        qz = math.exp(-math.pi * _norm2(z) / (sigma * sigma)) / sampler.totals[u_target]
        acc = min(1.0, qz / (M * py)) if py > 0.0 else 0.0
        proposal_total += py
        accepted[z] = accepted.get(z, 0.0) + py * acc
        rows += 1
    accepted_total = sum(accepted.values())
    if proposal_total <= 0.0 or target_total <= 0.0 or accepted_total <= 0.0:
        raise ValueError("exact block の重みが 0")
    union = set(target) | set(accepted)
    tv = 0.5 * sum(
        abs(accepted.get(z, 0.0) / accepted_total - target.get(z, 0.0))
        for z in union
    )
    # target の打ち切り外 mass（通常は無視できる）も TV に含める。
    tv += 0.5 * max(0.0, 1.0 - target_total)
    return {
        "u": u,
        "u_target": u_target,
        "shift": list(shift),
        "sigma": sigma,
        "M": M,
        "states": rows,
        "target_states": len(target),
        "target_mass_enumerated": target_total,
        "acceptance_rate": accepted_total / proposal_total,
        "tv_accepted_vs_target": tv,
        "scope": (
            "1 block, lift truncation 付き exact TV。target は shift 後の "
            "coset Gaussian とし、coset 正規化定数を含む。全層 joint ではない。"
        ),
    }


# ---- decoding / witness recovery audit ----

def decoding_audit(p: Params, A, target: list[int], witness: list[int],
                   sigma: float, norm_bound: int) -> dict:
    """target = (I⊗A)witness から短い witness を復号できるかを toy で数える。

    すべての y ∈ [-B,B]^{len(witness)} を列挙し、(I⊗A)y = target を満たす
    候補数と、coset Gaussian の posterior で真の witness が得られる確率を返す。
    """
    if type(norm_bound) is not int or norm_bound < 0:
        raise ValueError("norm_bound は 0 以上の整数")
    if len(witness) != p.s_len(0):
        raise ValueError("witness は s_0 の長さ")
    states = (2 * norm_bound + 1) ** len(witness)
    if states > MAX_EXACT_STATES:
        raise ValueError(
            f"列挙状態数 {states} が上限 {MAX_EXACT_STATES} を超える"
        )
    target = [x % p.q for x in target]
    candidates = []
    total = 0.0
    true_weight = 0.0
    for y in itertools.product(range(-norm_bound, norm_bound + 1),
                               repeat=len(witness)):
        if _IA(p, A, list(y)) != target:
            continue
        w = math.exp(-math.pi * _norm2(y) / (sigma * sigma))
        candidates.append((list(y), w))
        total += w
        if list(y) == list(witness):
            true_weight = w
    candidates.sort(key=lambda t: -t[1])
    return {
        "sigma": sigma,
        "norm_bound": norm_bound,
        "states_enumerated": states,
        "candidates": len(candidates),
        "top": [{"y": y, "weight": w} for y, w in candidates[:10]],
        "top_probability": (candidates[0][1] / total) if candidates and total > 0 else 0.0,
        "true_witness_probability": (true_weight / total) if total > 0 else 0.0,
        "true_witness_found": true_weight > 0.0,
        "scope": "toy の列挙による posterior。実パラメータの復号攻撃ではない。",
    }


def decoding_f_audit(p: Params, A, target: list[int], true_f: list[int],
                     sigma: float, norm_bound: int) -> dict:
    """ell=0 の randomized t から f の posterior を toy で数える。

    (I⊗A)s_0 = t を満たす短い s_0 を列挙し、f = G s_0 で f に集約する。
    実パラメータの復号攻撃ではなく、toy の f 候補数を確認するためのもの。
    """
    if p.ell != 0:
        raise ValueError("f の復号集計は ell=0 のみ対応")
    if type(norm_bound) is not int or norm_bound < 0:
        raise ValueError("norm_bound は 0 以上の整数")
    if len(true_f) != p.L:
        raise ValueError("true_f の長さが L と違う")
    states = (2 * norm_bound + 1) ** p.s_len(0)
    if states > MAX_EXACT_STATES:
        raise ValueError(
            f"列挙状態数 {states} が上限 {MAX_EXACT_STATES} を超える"
        )
    target = [x % p.q for x in target]
    weights: dict[tuple[int, ...], float] = {}
    for y in itertools.product(range(-norm_bound, norm_bound + 1),
                               repeat=p.s_len(0)):
        if _IA(p, A, list(y)) != target:
            continue
        f_cand = tuple(gadget(
            list(y), p.n, p.alpha, p.delta, p.q, p.gadget_layout))
        w = math.exp(-math.pi * _norm2(y) / (sigma * sigma))
        weights[f_cand] = weights.get(f_cand, 0.0) + w
    total = sum(weights.values())
    ranked = sorted(weights.items(), key=lambda t: -t[1])
    true_key = tuple(x % p.q for x in true_f)
    true_w = weights.get(true_key, 0.0)
    return {
        "sigma": sigma,
        "norm_bound": norm_bound,
        "states_enumerated": states,
        "s_candidates": sum(1 for _ in weights),
        "f_candidates": len(weights),
        "top": [
            {"f": list(f), "probability": w / total}
            for f, w in ranked[:10]
        ] if total > 0 else [],
        "top_probability": (ranked[0][1] / total) if ranked and total > 0 else 0.0,
        "true_f_probability": (true_w / total) if total > 0 else 0.0,
        "true_f_found": true_w > 0.0,
        "scope": (
            "ell=0 の toy t から、短い s_0 全列挙 + Gaussian 重みで f の "
            "posterior を集計。実パラメータの復号攻撃ではない。"
        ),
    }


# ---- audit runner ----

def _make_instance(p: Params, A, f: list[int], x: int) -> tuple[Statement, Witness]:
    t, s = commit(p, A, f)
    if p.tau == 1:
        X = univariate_points(p, x % p.q)
    else:
        raise ValueError("toy は tau=1 のみ対応")
    u = evaluate(p, X, f)
    return Statement(A=A, t=t, X=X, u=u), Witness(s=s, f=f)


def _categorical_tv(a: list, b: list) -> float:
    if not a or not b:
        return 0.0
    ca: dict = {}
    cb: dict = {}
    for x in a:
        ca[x] = ca.get(x, 0) + 1
    for x in b:
        cb[x] = cb.get(x, 0) + 1
    keys = set(ca) | set(cb)
    return 0.5 * sum(
        abs(ca.get(k, 0) / len(a) - cb.get(k, 0) / len(b)) for k in keys
    )


def _projection_values(samples: list[list[int]], dim: int,
                       mean_dir: list[float] | None) -> dict:
    out = {}
    for i in range(min(dim, 8)):
        out[f"coord_{i}"] = [x[i] for x in samples]
    out["max_abs"] = [_max_abs(x) for x in samples]
    if mean_dir is not None and any(mean_dir):
        out["mean_diff_projection"] = [
            sum(xi * di for xi, di in zip(x, mean_dir)) for x in samples
        ]
    return out


def _projection_tv(name: str, a: list, b: list) -> float:
    if name == "mean_diff_projection":
        return _tv_hist(a, b)
    return _categorical_tv(a, b)


def _feature_tv(samples_a: list[list[int]], samples_b: list[list[int]],
                *, permutation_reps: int = 50) -> dict:
    """生ベクトルの簡単な projection で経験 TV を測る（攻撃の下限）。

    整数座標は値ごとの経験 TV、mean 方向への射影だけ histogram TV。
    有限標本で TV が膨らむので、pool を並べ替えた帰無分布も併記する。
    """
    if not samples_a or not samples_b:
        return {"tv_max": 0.0, "projections": {},
                "permutation_null_tv_max_mean": 0.0,
                "permutation_null_tv_max_p95": 0.0,
                "excess_over_null_mean": 0.0, "permutation_reps": 0}
    dim = len(samples_a[0])
    if any(len(x) != dim for x in samples_a + samples_b):
        raise ValueError("feature 次元が揃っていない")
    mean_a = [sum(x[i] for x in samples_a) / len(samples_a) for i in range(dim)]
    mean_b = [sum(x[i] for x in samples_b) / len(samples_b) for i in range(dim)]
    mean_dir = [x - y for x, y in zip(mean_a, mean_b)]
    pa = _projection_values(samples_a, dim, mean_dir)
    pb = _projection_values(samples_b, dim, mean_dir)
    projections = {
        name: _projection_tv(name, pa[name], pb[name]) for name in pa
    }
    tv_max = max(projections.values())
    pooled = list(samples_a) + list(samples_b)
    rng = random.Random(0x5EED)
    nulls = []
    n_a = len(samples_a)
    for _ in range(permutation_reps):
        rng.shuffle(pooled)
        a2 = pooled[:n_a]
        b2 = pooled[n_a:]
        pa2 = _projection_values(a2, dim, mean_dir)
        pb2 = _projection_values(b2, dim, mean_dir)
        nulls.append(max(
            _projection_tv(name, pa2[name], pb2[name]) for name in pa2
        ))
    nulls.sort()
    p_value = (sum(1 for x in nulls if x >= tv_max) + 1) / (len(nulls) + 1)
    return {
        "tv_max": tv_max,
        "projections": projections,
        "permutation_null_tv_max_mean": statistics.mean(nulls),
        "permutation_null_tv_max_p95": nulls[int(0.95 * (len(nulls) - 1))],
        "excess_over_null_mean": tv_max - statistics.mean(nulls),
        "permutation_p_value": p_value,
        "permutation_reps": len(nulls),
    }


def _tv_hist(a: list[float], b: list[float], bins: int = 40) -> float:
    if not a or not b:
        return 0.0
    lo = min(min(a), min(b))
    hi = max(max(a), max(b))
    if hi <= lo:
        return 0.0
    width = (hi - lo) / bins
    ha = [0] * bins
    hb = [0] * bins
    for x in a:
        ha[min(bins - 1, int((x - lo) / width))] += 1
    for x in b:
        hb[min(bins - 1, int((x - lo) / width))] += 1
    return 0.5 * sum(abs(x / len(a) - y / len(b))
                     for x, y in zip(ha, hb))


def run_audit(p: Params, *, a_seed: int = 0, message_seed: int = 0,
              x: int = 12345,
              sigma_outer: float = 10.0,
              sigma_inner: float = 100.0,
              M_outer: float = 10.0,
              M_inner: float | None = None,
              challenge_bits: int = 1,
              sessions: int = 16,
              seed: int = 0,
              inner_norm_factor: float = 4.0,
              decoding_norm_bound: int = 8,
              exact_block: bool = True) -> dict:
    if p.n != 1:
        raise ValueError("この toy 監査は n=1 のみ対応")
    if p.tau != 1:
        raise ValueError("この toy 監査は tau=1 のみ対応")
    if not (sigma_outer > 0 and sigma_inner > 0):
        raise ValueError("sigma は正")
    started = time.perf_counter()
    A = random_setup(p, a_seed).A_list()
    mrng = random.Random(message_seed)
    f0 = [mrng.randrange(p.q) for _ in range(p.L)]
    f1 = [mrng.randrange(p.q) for _ in range(p.L)]
    if f0 == f1:
        f1[0] = (f1[0] + 1) % p.q
    stmt0, wit0 = _make_instance(p, A, f0, x)
    stmt1, wit1 = _make_instance(p, A, f1, x)
    sampler = BlockGaussianSampler(p, sigma_outer)
    inner_norm_bound = max(1, int(math.ceil(inner_norm_factor * sigma_inner)))
    if M_inner is None:
        M_inner = 2.0
    oracle = Sha256Oracle()

    proofs0 = []
    proofs1 = []
    sims0 = []
    sims1 = []
    verify0 = []
    verify1 = []
    attempts_outer = []
    attempts_inner = []
    sizes = []
    for i in range(sessions):
        rng = random.Random(seed * 1000 + i)
        proof0 = compressed_prove(
            p, A, stmt0, wit0, sigma_outer, sigma_inner, rng,
            M_outer=M_outer, M_inner=M_inner,
            challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=oracle)
        ok, reason = compressed_verify(
            p, A, stmt0, proof0, challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=oracle)
        verify0.append({"ok": ok, "reason": reason})
        proofs0.append(proof0)
        attempts_outer.append(proof0["outer_attempts"])
        attempts_inner.append(proof0["inner_attempts"])
        sizes.append(compressed_proof_bits(p, proof0))

        rng = random.Random(seed * 1000 + 500 + i)
        proof1 = compressed_prove(
            p, A, stmt1, wit1, sigma_outer, sigma_inner, rng,
            M_outer=M_outer, M_inner=M_inner,
            challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=oracle)
        ok, reason = compressed_verify(
            p, A, stmt1, proof1, challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=oracle)
        verify1.append({"ok": ok, "reason": reason})
        proofs1.append(proof1)

        sim_oracle = ProgrammableOracle()
        sim0 = compressed_simulate(
            p, A, stmt0, sigma_outer, sigma_inner,
            random.Random(seed * 1000 + 100 + i),
            challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=sim_oracle)
        ok, reason = compressed_verify(
            p, A, stmt0, sim0, challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=sim_oracle)
        sims0.append({**sim0, "verify": {"ok": ok, "reason": reason}})
        sim_oracle = ProgrammableOracle()
        sim1 = compressed_simulate(
            p, A, stmt1, sigma_outer, sigma_inner,
            random.Random(seed * 1000 + 600 + i),
            challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=sim_oracle)
        ok, reason = compressed_verify(
            p, A, stmt1, sim1, challenge_bits=challenge_bits,
            inner_norm_bound=inner_norm_bound, oracle=sim_oracle)
        sims1.append({**sim1, "verify": {"ok": ok, "reason": reason}})

    features0 = [pr["w"] + pr["inner"]["u"] for pr in proofs0]
    features1 = [pr["w"] + pr["inner"]["u"] for pr in proofs1]
    sim_features0 = [pr["w"] + pr["inner"]["u"] for pr in sims0]
    sim_features1 = [pr["w"] + pr["inner"]["u"] for pr in sims1]
    honest_sim0_tv = _feature_tv(features0, sim_features0)
    honest_sim1_tv = _feature_tv(features1, sim_features1)
    cross_feature_tv = _feature_tv(features0, features1)

    exact_rows = []
    if exact_block:
        sigma_exact = sigma_outer
        sampler2 = BlockGaussianSampler(p, sigma_exact)
        chain_exact = sample_mask_chain(
            p, A, sigma_exact,
            random.Random(seed * 1000 + 777), sampler=sampler2)
        layer_choices = sorted({0, p.ell})
        for M in sorted({M_outer, 1.0, 2.0, 10.0, 25.0, 100.0}):
            if not (M >= 1.0 and math.isfinite(M)):
                continue
            for j in layer_choices:
                try:
                    if j == p.ell:
                        u_full = chain_exact["h"]
                    else:
                        u_full = _IA(p, A, chain_exact["y"][j + 1])
                    u_block = u_full[0] % p.q
                    shift = [x for x in wit0.s[j][:p.alpha]]
                    row = exact_block_acceptance_tv(
                        sampler2, u_block, shift, sigma_exact, M)
                    row["layer"] = j
                    row["block_index"] = 0
                    row["c"] = 1
                    exact_rows.append(row)
                except ValueError as exc:
                    exact_rows.append({"sigma": sigma_exact, "M": M,
                                       "layer": j, "error": str(exc)})

    decoding_det = None
    try:
        decode_states = p.q ** p.L
        if decode_states > MAX_EXACT_STATES:
            raise ValueError(
                f"q^L = {decode_states} が上限 {MAX_EXACT_STATES} を超える"
            )
        matches = []
        for vals in itertools.product(range(p.q), repeat=p.L):
            f_candidate = list(vals)
            t_candidate, _ = commit(p, A, f_candidate)
            if [x % p.q for x in t_candidate] == [x % p.q for x in stmt0.t]:
                matches.append(f_candidate)
        decoding_det = {
            "states_enumerated": decode_states,
            "matches": len(matches),
            "true_f_found": f0 in matches,
            "unique": len(matches) == 1,
            "candidate_top": matches[:10],
            "scope": "決定的 G^{-1} commitment の t から f を全列挙で復号する toy 検査。",
        }
    except ValueError as exc:
        decoding_det = {"error": str(exc)}

    decoding_rand = None
    try:
        rng_rand = random.Random(seed * 1000 + 888)
        t_rand, s_rand = randomized_commit(
            p, A, f0, sigma_outer, rng_rand, mode="all")
        dec = decoding_audit(
            p, A, t_rand, s_rand[0], sigma_outer, decoding_norm_bound)
        dec["s0_max_abs"] = _max_abs(s_rand[0])
        dec["target"] = t_rand
        dec["scope"] = (
            "randomized G^{-1}_rand commitment の t を、短い s_0 の全列挙で"
            "復号できるかを toy で数える。実パラメータの復号攻撃ではない。"
        )
        decoding_rand = dec
    except ValueError as exc:
        decoding_rand = {"error": str(exc)}

    decoding_det_witness = None
    try:
        dec2 = decoding_audit(
            p, A, stmt0.t, wit0.s[0], sigma_outer, decoding_norm_bound)
        dec2["scope"] = (
            "決定的 G^{-1} witness の t を、構造を使わず短い s_0 全列挙で"
            "復号した posterior。構造を使うと別途 deterministic_f が全復号する。"
        )
        decoding_det_witness = dec2
    except ValueError as exc:
        decoding_det_witness = {"error": str(exc)}

    f_posterior = {}
    if p.ell == 0:
        try:
            f_posterior["deterministic_t"] = decoding_f_audit(
                p, A, stmt0.t, f0, sigma_outer, decoding_norm_bound)
        except ValueError as exc:
            f_posterior["deterministic_t"] = {"error": str(exc)}
        try:
            t_rand2, _ = randomized_commit(
                p, A, f0, sigma_outer, random.Random(seed * 1000 + 889),
                mode="all")
            f_posterior["randomized_t"] = decoding_f_audit(
                p, A, t_rand2, f0, sigma_outer, decoding_norm_bound)
        except ValueError as exc:
            f_posterior["randomized_t"] = {"error": str(exc)}
    else:
        f_posterior = {"skipped": "f 集計は ell=0 のみ"}

    explicit_bits = None
    if proofs0:
        explicit_bits = explicit_proof_bits(
            p, proofs0[0]["z_layers_audit_only"], proofs0[0]["w"])

    return {
        "status": "toy_btt22_fs_audit",
        "params": _params_dict(p),
        "setup": {"a_seed": a_seed, "A": A},
        "messages": {"f0": f0, "f1": f1, "x": x, "message_seed": message_seed},
        "config": {
            "sigma_outer": sigma_outer,
            "sigma_inner": sigma_inner,
            "M_outer": M_outer,
            "M_inner": M_inner,
            "challenge_bits": challenge_bits,
            "sessions": sessions,
            "inner_norm_bound": inner_norm_bound,
            "decoding_norm_bound": decoding_norm_bound,
            "hash": oracle.name,
        },
        "proofs": {
            "verify_f0": verify0,
            "verify_f1": verify1,
            "all_verified": all(v["ok"] for v in verify0 + verify1),
            "compressed_bits": sizes,
            "compressed_bits_mean": statistics.mean(sizes) if sizes else None,
            "explicit_z_bits": explicit_bits,
            "succinct_ratio_explicit_over_compressed": (
                explicit_bits / statistics.mean(sizes)
                if explicit_bits and sizes else None
            ),
            "outer_attempts_mean": statistics.mean(attempts_outer) if attempts_outer else None,
            "inner_attempts_mean": statistics.mean(attempts_inner) if attempts_inner else None,
        },
        "hiding": {
            "honest_vs_simulator_f0_feature_tv": honest_sim0_tv,
            "honest_vs_simulator_f1_feature_tv": honest_sim1_tv,
            "honest_f0_vs_f1_feature_tv_reference": cross_feature_tv,
            "simulator_verified": all(
                s["verify"]["ok"] for s in sims0 + sims1),
            "note": (
                "ZK 診断は同一 statement 上の honest vs simulator。"
                "f0 vs f1 は statement が違うため参考値であり、"
                "commitment の統計的隠蔽は randomized_commitment の exact TV を見る。"
            ),
        },
        "exact_block_acceptance": exact_rows,
        "decoding": {
            "deterministic_f_enumeration": decoding_det,
            "deterministic_t_short_preimage": decoding_det_witness,
            "randomized_t_short_preimage": decoding_rand,
            "f_posterior": f_posterior,
        },
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "elapsed_seconds": round(time.perf_counter() - started, 6),
        },
        "scope": (
            "公開 chapter §1.2 の式(2)から作った toy 候補。"
            "[BTT22] の RejSamp と同じ形の受理確率と FSwA を実装したが、"
            "論文の M・パラメータ・challenge 空間・CMNW24 compressed opening proof "
            "そのものではない。"
        ),
        "caveats": [
            "challenge は scalar bit（challenge_bits=1）を既定にした toy 仮定。",
            "outer の M は論文のパラメータ導出ではなく調整値。",
            "inner proof は (I⊗A)z=t' の短い preimage の知識を示す toy で、CMNW24 の compressed opening proof そのものではない。",
            "z_j は送らないが、inner proof の W,u を送るため proof size はゼロではない。",
            "統計的距離は toy の Monte Carlo / 1 block exact であり、証明ではない。",
            "乱数は random.Random で暗号用ではない。",
        ],
    }


def preset_params(name: str) -> Params:
    if name == "toy":
        return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)
    if name == "toy31":
        return Params(q=31, n=1, r=2, kappa=1, tau=1, ell=2, delta=4, beta=1)
    if name == "tiny_alpha1":
        # α=1, s_0 長 2。exact block / inner response の列挙用。
        return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=8, beta=1)
    if name == "tiny0":
        # ℓ=0, L=2, α=1。決定的 f の全列挙と 1 層 mask chain 用。
        return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=0, delta=8, beta=1)
    raise ValueError(f"未知の preset: {name}")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_zk_fs",
        description="MNO26 §1.2 mask chain の BTT22 rejection + FSwA toy 監査",
    )
    ap.add_argument("--preset", choices=("toy", "toy31", "tiny0", "tiny_alpha1"),
                    default="tiny_alpha1")
    ap.add_argument("--q", type=int, default=None)
    ap.add_argument("--n", type=int, default=None)
    ap.add_argument("--r", type=int, default=None)
    ap.add_argument("--kappa", type=int, default=None)
    ap.add_argument("--tau", type=int, default=None)
    ap.add_argument("--ell", type=int, default=None)
    ap.add_argument("--delta", type=int, default=None)
    ap.add_argument("--beta", type=int, default=None)
    ap.add_argument("--sigma-outer", type=float, default=10.0)
    ap.add_argument("--sigma-inner", type=float, default=100.0)
    ap.add_argument("--M-outer", type=float, default=10.0)
    ap.add_argument("--M-inner", type=float, default=None)
    ap.add_argument("--challenge-bits", type=int, default=1)
    ap.add_argument("--sessions", type=int, default=16)
    ap.add_argument("--a-seed", type=int, default=0)
    ap.add_argument("--message-seed", type=int, default=0)
    ap.add_argument("--x", type=int, default=12345)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--inner-norm-factor", type=float, default=4.0)
    ap.add_argument("--decoding-norm-bound", type=int, default=8)
    ap.add_argument("--no-exact-block", action="store_true")
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    base = preset_params(args.preset)
    overrides = {
        "q": args.q, "n": args.n, "r": args.r, "kappa": args.kappa,
        "tau": args.tau, "ell": args.ell, "delta": args.delta,
        "beta": args.beta,
    }
    p = replace(base, **{k: v for k, v in overrides.items() if v is not None})
    if p.n != 1 or p.tau != 1:
        ap.error("この toy 監査は n=1, tau=1 のみ対応")
    result = run_audit(
        p, a_seed=args.a_seed, message_seed=args.message_seed, x=args.x,
        sigma_outer=args.sigma_outer, sigma_inner=args.sigma_inner,
        M_outer=args.M_outer, M_inner=args.M_inner,
        challenge_bits=args.challenge_bits, sessions=args.sessions,
        seed=args.seed, inner_norm_factor=args.inner_norm_factor,
        decoding_norm_bound=args.decoding_norm_bound,
        exact_block=not args.no_exact_block,
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if args.out is not None:
        write_new_json(args.out, result)
        print(f"saved: {args.out}")


if __name__ == "__main__":
    main()
