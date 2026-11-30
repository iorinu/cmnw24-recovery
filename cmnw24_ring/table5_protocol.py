"""Table5-inspired block bridge を既存 Appendix A 対話へ結び付ける小規模 CPU 経路。"""
from __future__ import annotations

import random
from dataclasses import dataclass

from .params import RingParams
from .recovery import recover as ring_recover
from .scheme import Prover, Transcript, eval_vectors, make_instance, run_session, sample_B, sample_P, verify as ring_verify
from .table5_bridge import bridge, check_public_bridge
from .table5_sparse import sample_sparse_challenge, validate_sparse_challenge


@dataclass
class Table5Statement:
    inner: object
    x: int
    y: int
    g: list
    z: list


def ring_params(profile):
    return RingParams(profile.q, profile.d, profile.n, profile.delta, profile.kappa, profile.lam,
                      profile.r0, profile.r1, profile.r2, profile.ring_L, profile.label)


def make_table5_instance(profile, rng, scalar_coeffs=None, x=None):
    """scalar witness を正準 d 係数ブロックへ写して inner statement を生成する。"""
    profile.validate()
    p = ring_params(profile)
    if scalar_coeffs is None:
        scalar_coeffs = [rng.randrange(p.q) for _ in range(profile.scalar_L)]
    if x is None:
        x = rng.randrange(p.q)
    g, z, y = bridge(profile, scalar_coeffs, x)
    f = [scalar_coeffs[j*p.d:(j+1)*p.d] for j in range(profile.ring_L)]
    inner, witness = make_instance(p, rng, f=f, z=z)
    if inner.u != g:
        raise ArithmeticError("block evaluation mismatch between bridge and native statement")
    return Table5Statement(inner, x, y, g, z), witness


def table5_session(profile, stmt, prover, rng):
    p = ring_params(profile)
    c1 = [sample_sparse_challenge(profile, rng) for _ in range(p.r0)]
    c2 = [sample_sparse_challenge(profile, rng) for _ in range(p.r1)]
    fixed = Transcript([], c1, [], [], sample_P(p, rng), [], sample_B(p, rng), [], c2, [])
    # 同じ検証者 RNG から P/B も生成し、固定チャレンジだけ疎分布に差し替える。
    return run_session(p, stmt.inner, prover, rng, fixed=fixed)


def verify_table5(profile, stmt, tr):
    profile.validate()
    try:
        if (stmt is None or tr is None or
                not _canonical_nested(stmt.inner, profile.q, skip={"cache"}) or
                not _canonical_nested(tr, profile.q, skip={"P"})):
            return False, ["format_public"]
        if not check_public_bridge(profile, stmt.x, stmt.y, stmt.g, stmt.z):
            return False, ["bridge"]
        if stmt.inner.u != stmt.g or stmt.inner.z != stmt.z:
            return False, ["bridge_statement_binding"]
        expected = eval_vectors(ring_params(profile), stmt.z)
        if any(getattr(stmt.inner, name) != value for name, value in zip(("x0", "x1", "x2"), expected)):
            return False, ["bridge_eval_vectors"]
    except (AttributeError, TypeError, ValueError):
        return False, ["format_bridge"]
    try:
        ok, errors = ring_verify(ring_params(profile), stmt.inner, tr)
    except (AttributeError, TypeError, ValueError, IndexError, OverflowError):
        return False, ["format_public"]
    if not ok:
        return False, errors
    if not all(validate_sparse_challenge(profile, c) for c in tr.c1 + tr.c2):
        return False, ["challenge_weight_39"]
    return ok, errors


def _canonical_nested(value, q, skip=frozenset()):
    """公開係数は bool を含まない正準 Python int のみ許す。"""
    if hasattr(value, "__dict__"):
        return _canonical_nested(vars(value), q, skip)
    if type(value) is int:
        return 0 <= value < q
    if isinstance(value, list):
        return all(_canonical_nested(item, q) for item in value)
    if isinstance(value, dict):
        return all(key in skip or _canonical_nested(item, q) for key, item in value.items())
    if isinstance(value, (bytes, bytearray)):
        return True
    return False


def recover_table5(profile, stmt, transcripts):
    profile.validate()
    if stmt is None or transcripts is None or getattr(stmt, "inner", None) is None:
        raise ValueError("malformed Table5 recovery input")
    accepted = [i for i, tr in enumerate(transcripts) if verify_table5(profile, stmt, tr)[0]]
    rejected = [i for i in range(len(transcripts)) if i not in set(accepted)]
    try:
        result = ring_recover(ring_params(profile), stmt.inner, [transcripts[i] for i in accepted])
    except (AttributeError, TypeError, ValueError, IndexError, OverflowError) as exc:
        raise ValueError("malformed Table5 recovery statement") from exc
    result.accepted = accepted
    result.rejected = rejected
    result.checks["bridge_public"] = check_public_bridge(profile, stmt.x, stmt.y, stmt.g, stmt.z)
    result.checks["bridge_statement_binding"] = stmt.inner.u == stmt.g and stmt.inner.z == stmt.z
    if result.status == "recovered" and not all(result.checks.values()):
        result.status, result.f = "recovered_checks_failed", None
    return result


def run_tiny(profile, seed=0, sessions=None):
    """実寸 d の小規模 complete recovery smoke。真値は比較時だけ使用する。"""
    p = ring_params(profile)
    count = sessions if sessions is not None else p.r0*p.r1 + 2
    rng = random.Random(seed)
    stmt, wit = make_table5_instance(profile, rng)
    prover = Prover(p, stmt.inner, wit)
    transcripts = [table5_session(profile, stmt, prover, rng) for _ in range(count)]
    verdicts = [verify_table5(profile, stmt, tr) for tr in transcripts]
    result = recover_table5(profile, stmt, transcripts)
    return {"metadata": profile.metadata(), "seed": seed, "rng": "random.Random",
            "planned": count, "accepted": sum(ok for ok, _ in verdicts),
            "rejected_reasons": [why for ok, why in verdicts if not ok],
            "status": result.status, "checks": result.checks,
            "truth": {"f": result.f == wit.f[:p.L] if result.f is not None else None,
                      "s1": result.s1 == wit.s1 if result.s1 is not None else None,
                      "s2": result.s2 == wit.s2 if result.s2 is not None else None},
            "layers": result.layers}
