"""MNO26 chapter Fig. 2 の multi-round Fischlin transform を toy で実装する。

chapter §3.3 の transform は、base protocol を Fiat-Shamir 風の hash 関数
`F_1, ..., F_s` で駆動し、最終 proof に `t` 個の受理済み transcript と
challenge index `(j_1, ..., j_t)` を含める。本モジュールは、その proof 生成と
検証を toy で実装し、proof に含まれる transcript から witness を復元する。

重要な限界:
- 対象は chapter の **非 ZK の base protocol** である。base protocol の最初の
  prover message は `y_0 = s_0` を平文で含むため、proof から witness が漏れる。
- MNO26 の statistically hiding 主張は full version の ZK/masking variant に
  ついてのものであり、本モジュールはその variant を実装・攻撃していない。
- `F_m` と `H` は SHA-256 を使った toy の random-oracle 代用であり、ROM の
  厳密な実装でも、論文の hash 構成でもない。
- パラメータ・`t`・`k_m`・H の出力ビット数は toy の選択で、論文の値ではない。
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import random
import sys
import time
from pathlib import Path

from . import binding as B
from .kron import apply_CT_kron_I
from .mno26_fischlin_leak import (
    _truth_check,
    recover_fischlin_witness,
)
from .params import Params
from .scheme import (
    Statement,
    Transcript,
    Witness,
    make_instance,
    partial_eval,
    verify,
)


def preset_params() -> dict[str, Params]:
    """toy のパラメータ。論文のパラメータではない。"""
    return {
        "toy_r2_k1_l2": Params(q=67_108_859, n=1, r=2, kappa=1, tau=1,
                               ell=2, delta=2, beta=1),
        "toy_r4_k2_l2": Params(q=67_108_859, n=1, r=4, kappa=2, tau=1,
                               ell=2, delta=2, beta=1),
    }


def _json_bytes(value) -> bytes:
    """hash 入力用の決定的な JSON 表現。"""
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def _digest(*parts) -> bytes:
    """domain separation 付き SHA-256。"""
    h = hashlib.sha256()
    for part in parts:
        h.update(_json_bytes(part))
        h.update(b"|")
    return h.digest()


def _hash_bits(*parts, nbits: int) -> list[int]:
    if nbits < 1:
        raise ValueError("nbits は 1 以上が必要")
    raw = _digest(*parts)
    need = (nbits + 7) // 8
    if need > len(raw):
        raise ValueError("SHA-256 の出力より長いビット数は指定できない")
    return [(raw[i // 8] >> (i % 8)) & 1 for i in range(nbits)]


def _challenge_matrix(p: Params, m: int, x_ser: str, a_msgs: list[dict],
                      c_msgs: list[list[list[int]]],
                      j_prefix: list[int]) -> list[list[int]]:
    """F_m(x, tau, j_1, ..., j_m) を C_m 上の matrix に写す。"""
    need = p.r * p.kappa * p.kappa
    bits = _hash_bits("F", m, x_ser, {"a": a_msgs, "c": c_msgs}, j_prefix,
                      nbits=need)
    return [bits[r * p.kappa:(r + 1) * p.kappa] for r in range(p.r * p.kappa)]


def _statement_ser(p: Params, stmt: Statement) -> str:
    """公開 statement とパラメータを hash 入力用に直列化する。"""
    return json.dumps({
        "params": {
            "q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa,
            "tau": p.tau, "ell": p.ell, "delta": p.delta,
            "beta0": p.beta0,
        },
        "statement": {"A": stmt.A, "t": stmt.t, "X": stmt.X, "u": stmt.u},
    }, separators=(",", ":"), sort_keys=True)


def _transcript_dict(tr: Transcript) -> dict:
    return {"y": tr.y, "v": tr.v, "C": tr.C}


def _first_message(tr: Transcript) -> dict:
    return {"y": tr.y[0], "v": tr.v[0]}


def _h_zero(a1s: list[dict], i: int, x_ser: str, tr: Transcript,
            j: list[int], h_bits: int) -> bool:
    """H(a_1, i, x, pi_i, j_i) = 0^h_bits を検査する（i は 1 始まり）。"""
    return all(bit == 0 for bit in _hash_bits(
        "H", a1s, i, x_ser, _transcript_dict(tr), j, nbits=h_bits))


def _session_with_indices(p: Params, stmt: Statement, wit: Witness,
                          j: list[int], x_ser: str) -> Transcript:
    """F_m 由来の challenge で 1 本の base transcript を生成する。

    証明者は base protocol の正直な prover で、乱数を使わない。したがって
    同じ j と同じ witness からは常に同じ transcript が得られる。
    """
    s = [list(v) for v in wit.s]
    f = list(wit.f)
    tr = Transcript()
    a_msgs: list[dict] = []
    for i in range(p.ell + 1):
        tr.y.append(list(s[0]))
        tr.v.append(partial_eval(p, stmt.X, f, p.ell - i))
        a_msgs.append({"y": tr.y[-1], "v": tr.v[-1]})
        if i == p.ell:
            break
        C = _challenge_matrix(p, i + 1, x_ser, a_msgs, tr.C, j[:i + 1])
        tr.C.append([list(row) for row in C])
        s = [apply_CT_kron_I(C, s[k + 1],
                             p.r ** (k + 1) * p.n * p.tau * p.alpha, None)
             for k in range(len(s) - 1)]
        f = apply_CT_kron_I(C, f, p.r ** (p.ell - i) * p.n * p.tau, p.q)
    return tr


def _increment_k(j: list[int], k: list[int]) -> list[int] | None:
    """Fig. 2 の increment_k。最後の j_m < k_m を進め、後ろを 1 に戻す。"""
    out = list(j)
    for m in range(len(out) - 1, -1, -1):
        if out[m] < k[m]:
            out[m] += 1
            for t in range(m + 1, len(out)):
                out[t] = 1
            return out
    return None


def _proof_fingerprint(entries: list[dict]) -> str:
    payload = [{"j": e["j"], "tr": _transcript_dict(e["tr"])} for e in entries]
    return hashlib.sha256(_json_bytes(payload)).hexdigest()


def prove(p: Params, stmt: Statement, wit: Witness, t: int,
          k: list[int], h_bits: int,
          max_tries_per_transcript: int = 200_000) -> dict:
    """Fig. 2 の非対話証明を toy で生成する。

    base prover は決定的なので、`t` 本の first message はすべて同じになる。
    各 transcript は challenge index `j_i` を変えながら、H が 0^h_bits に
    なるまで再生成する。
    """
    if t < 1:
        raise ValueError("t は 1 以上が必要")
    if len(k) != p.ell or any(x < 1 for x in k):
        raise ValueError("k は各ラウンドの 1 以上の上限が必要")
    if max_tries_per_transcript < 1:
        raise ValueError("max_tries_per_transcript は 1 以上が必要")
    x_ser = _statement_ser(p, stmt)
    sample = _session_with_indices(p, stmt, wit, [1] * p.ell, x_ser)
    a1s = [_first_message(sample) for _ in range(t)]
    entries: list[dict] = []
    tries_total = 0
    for i in range(t):
        j = [1] * p.ell
        tries = 0
        while True:
            tr = _session_with_indices(p, stmt, wit, j, x_ser)
            tries += 1
            tries_total += 1
            if _h_zero(a1s, i + 1, x_ser, tr, j, h_bits):
                entries.append({"tr": tr, "j": list(j), "tries": tries})
                break
            nxt = _increment_k(j, k)
            if nxt is None:
                raise RuntimeError(
                    "challenge index を使い切った。k を増やすか h_bits を下げる")
            j = nxt
            if tries >= max_tries_per_transcript:
                raise RuntimeError("max_tries_per_transcript を超えた")
    return {
        "proof": entries,
        "t": t,
        "k": list(k),
        "h_bits": h_bits,
        "tries_total": tries_total,
        "fingerprint_sha256": _proof_fingerprint(entries),
        "a1s": a1s,
    }


def verify_proof(p: Params, stmt: Statement, proof: dict) -> tuple[bool, str]:
    """Fig. 2 の verifier を toy で実装する。"""
    entries = proof.get("proof")
    t = proof.get("t")
    k = proof.get("k")
    h_bits = proof.get("h_bits")
    if not isinstance(entries, list) or not entries:
        return False, "empty proof"
    if t != len(entries):
        return False, "t does not match transcript count"
    if not isinstance(k, list) or len(k) != p.ell or any(x < 1 for x in k):
        return False, "invalid k"
    if not isinstance(h_bits, int) or h_bits < 1:
        return False, "invalid h_bits"
    x_ser = _statement_ser(p, stmt)
    a1s = [_first_message(e["tr"]) for e in entries]
    for i, e in enumerate(entries):
        tr, j = e.get("tr"), e.get("j")
        if not isinstance(tr, Transcript) or not isinstance(j, list):
            return False, f"malformed transcript {i + 1}"
        if len(j) != p.ell or any(not (1 <= j[m] <= k[m]) for m in range(p.ell)):
            return False, f"bad challenge index at transcript {i + 1}"
        a_msgs: list[dict] = []
        for m in range(p.ell):
            a_msgs.append({"y": tr.y[m], "v": tr.v[m]})
            expected = _challenge_matrix(p, m + 1, x_ser, a_msgs,
                                         tr.C[:m], j[:m + 1])
            if expected != tr.C[m]:
                return False, f"F_{m + 1} mismatch at transcript {i + 1}"
        ok, reason = verify(p, stmt, tr)
        if not ok:
            return False, f"base verify failed at transcript {i + 1}: {reason}"
        if not _h_zero(a1s, i + 1, x_ser, tr, j, h_bits):
            return False, f"H mismatch at transcript {i + 1}"
    return True, "ok"


def _witness_summary(p: Params, wit: Witness) -> dict:
    """witness そのものではなく、監査用の fingerprint とノルムを返す。"""
    f_bytes = _json_bytes(wit.f)
    s_payload = [s for s in wit.s]
    return {
        "f_length": len(wit.f),
        "f_sha256": hashlib.sha256(f_bytes).hexdigest(),
        "s_lengths": [len(s) for s in s_payload],
        "s_sha256": hashlib.sha256(_json_bytes(s_payload)).hexdigest(),
        "f_norm": max((abs(x) for x in wit.f), default=0),
        "s_norms": [max((abs(x) for x in s), default=0) for s in s_payload],
    }


def _recovered_witness_summary(p: Params, recovery: dict) -> dict | None:
    """復元結果の s_j と f から fingerprint を作る（真の witness は使わない）。"""
    if not recovery["all_layers_recovered"] or recovery["f"] is None:
        return None
    layers = recovery["layers"]
    s = [layers[0]["s0"]] + [layer["s_j"] for layer in layers[1:]]
    return _witness_summary(p, Witness(s=s, f=recovery["f"]))


def run_transform_audit(p: Params, t: int = 16, k: list[int] | None = None,
                        h_bits: int = 8, seed: int = 20261213,
                        check_truth: bool = True,
                        max_tries_per_transcript: int = 200_000) -> dict:
    """Fig. 2 の proof を生成・検証し、proof から witness を復元する。"""
    if k is None:
        k = [64] * p.ell
    rng = random.Random(seed)
    stmt, wit = make_instance(p, rng)
    t0 = time.perf_counter()
    proof = prove(p, stmt, wit, t=t, k=k, h_bits=h_bits,
                  max_tries_per_transcript=max_tries_per_transcript)
    prove_seconds = time.perf_counter() - t0
    t0 = time.perf_counter()
    valid, reason = verify_proof(p, stmt, proof)
    verify_seconds = time.perf_counter() - t0
    transcripts = [e["tr"] for e in proof["proof"]]
    t0 = time.perf_counter()
    recovery = recover_fischlin_witness(p, stmt, transcripts)
    recover_seconds = time.perf_counter() - t0
    truth = _truth_check(p, wit, recovery) if check_truth else None
    return {
        "paper": {
            "label": "MNO26",
            "title": "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
            "venue": "ASIACRYPT 2026",
            "doi": "10.1007/978-3-032-45159-0_14",
        },
        "params": {
            "q": p.q, "n": p.n, "r": p.r, "kappa": p.kappa,
            "tau": p.tau, "ell": p.ell, "delta": p.delta,
            "beta0": p.beta0, "alpha": p.alpha, "L": p.L,
            "s_lengths": [p.s_len(j) for j in range(p.ell + 1)],
            "y_length": p.dims()["y"],
        },
        "transform": {
            "source": "chapter Fig. 2",
            "s": p.ell,
            "t": t,
            "k": list(k),
            "h_bits": h_bits,
            "hashes": "SHA-256 with domain separation; toy random-oracle substitute",
            "challenge_space": f"{{0,1}}^{{{p.r * p.kappa} x {p.kappa}}}",
            "prover_randomness": "base protocol is deterministic; r_i unused",
        },
        "proof": {
            "valid": valid,
            "reason": reason,
            "t": t,
            "tries_total": proof["tries_total"],
            "fingerprint_sha256": proof["fingerprint_sha256"],
            "bytes_canonical_json": len(_json_bytes([
                {"j": e["j"], "tr": _transcript_dict(e["tr"])}
                for e in proof["proof"]
            ])),
            "tries_per_transcript": [e["tries"] for e in proof["proof"]],
        },
        "recovery": {
            k: v for k, v in recovery.items() if k != "f"
        },
        "recovered_witness": _recovered_witness_summary(p, recovery),
        "truth_check": truth,
        "timings_seconds": {
            "prove": prove_seconds,
            "verify": verify_seconds,
            "recover": recover_seconds,
        },
        "caveats": [
            "chapter の非 ZK base protocol に対する toy 監査。full version の ZK/masking variant は未実装。",
            "base protocol の y_0 = s_0 漏洩を proof の t transcript から読む。格子仮定の破りではない。",
            "F_m と H は SHA-256 ベースの toy 代用で、ROM や論文の hash 構成の厳密実装ではない。",
            "t, k_m, h_bits は toy の選択で、論文パラメータではない。",
            "証明の受理と witness 復元は toy の rank に依存し、暗号学的成功確率の評価ではない。",
        ],
    }


def _parse_k(raw: str, ell: int) -> list[int]:
    values = [int(x) for x in raw.split(",") if x.strip()]
    if len(values) == 1:
        values *= ell
    if len(values) != ell or any(x < 1 for x in values):
        raise ValueError(f"k は 1 個または {ell} 個の 1 以上の整数が必要")
    return values


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.mno26_fischlin_transform",
        description="MNO26 chapter Fig. 2 の Fischlin transform を toy で監査",
    )
    ap.add_argument("--preset", default="toy_r2_k1_l2",
                    choices=sorted(preset_params()))
    ap.add_argument("--t", type=int, default=16, help="proof に含める transcript 数")
    ap.add_argument("--k", default="64",
                    help="challenge index の上限（1 個またはラウンド数分をカンマ区切り）")
    ap.add_argument("--h-bits", type=int, default=8,
                    help="H の 0^h_bits のビット数")
    ap.add_argument("--seed", type=int, default=20261213)
    ap.add_argument("--max-tries-per-transcript", type=int, default=200_000)
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    p = preset_params()[a.preset]
    k = _parse_k(a.k, p.ell)
    t0 = time.perf_counter()
    result = run_transform_audit(
        p, t=a.t, k=k, h_bits=a.h_bits, seed=a.seed,
        max_tries_per_transcript=a.max_tries_per_transcript,
    )
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "preset": a.preset,
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "toy の Fischlin transform 監査。ベンチマークではない。",
    }
    print(json.dumps({
        "proof_valid": result["proof"]["valid"],
        "proof_reason": result["proof"]["reason"],
        "tries_total": result["proof"]["tries_total"],
        "recovery_status": result["recovery"]["status"],
        "recovered_layers": result["recovery"]["recovered_layers"],
        "public_relation_holds": result["recovery"]["public_relation_holds"],
        "full_witness_matches_truth": (
            result["truth_check"]["full_witness_matches_truth"]
            if result["truth_check"] is not None else None
        ),
    }, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
