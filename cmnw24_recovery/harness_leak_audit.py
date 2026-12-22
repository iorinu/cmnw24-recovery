"""実験ハーネスの seed/RNG 漏洩を、公開結果 JSON から監査する。

目的:
- 結果 JSON に記録された公開 seed と公開コードだけで、instance と全 session の
  challenge を再生成し、witness が復元できるかを確認する。
- CUDA 結果 JSON の `rng` メタデータが、同じく公開 seed から session ごとの
  challenge を予測可能にしているかを確認する。

これは MNO26 のプロトコル攻撃ではない。再現性のために結果へ seed を残す実験
ハーネス側の漏洩であり、結果 JSON は秘密を意図していない。GPU 実装の再実行は
行わず、CUDA 側はメタデータの静的な監査に留める。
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
from .cost import estimate
from .experiments import compare_with_truth, gen_sessions, presets
from .recovery import recover
from .scheme import make_instance


def _json_bytes(value) -> bytes:
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_preset_for_params(params: dict, table: dict | None = None) -> str | None:
    """結果 JSON の params と完全一致するプリセット名を返す。"""
    table = table or presets()
    for name, p in table.items():
        if estimate(p)["params"] == params:
            return name
    return None


def _witness_summary(wit) -> dict:
    return {
        "f_length": len(wit.f),
        "f_sha256": _sha256_bytes(_json_bytes(wit.f)),
        "s_lengths": [len(s) for s in wit.s],
        "s_sha256": _sha256_bytes(_json_bytes(wit.s)),
        "f_norm": max((abs(x) for x in wit.f), default=0),
        "s_norms": [max((abs(x) for x in s), default=0) for s in wit.s],
    }


def _layer_sig(layer: dict) -> dict:
    keys = ("j", "rank", "full_rank", "determined", "first_full_at",
            "nullity_dim", "transcripts_used")
    return {k: layer.get(k) for k in keys}


def _compare_layers(expected: list[dict], actual: list[dict]) -> tuple[bool, list[dict]]:
    mismatches: list[dict] = []
    if len(expected) != len(actual):
        mismatches.append({"kind": "layer_count",
                           "expected": len(expected), "actual": len(actual)})
    for i, (a, b) in enumerate(zip(expected, actual)):
        sa, sb = _layer_sig(a), _layer_sig(b)
        if sa != sb:
            mismatches.append({"kind": "layer", "index": i,
                               "expected": sa, "actual": sb})
    return not mismatches, mismatches


def _compare_truth(expected: dict, actual: dict) -> tuple[bool, list[dict]]:
    keys = sorted(set(expected) | set(actual))
    mismatches = [
        {"key": k, "expected": expected.get(k), "actual": actual.get(k)}
        for k in keys if expected.get(k) != actual.get(k)
    ]
    return not mismatches, mismatches


def _compare_checks(expected: dict, actual: dict) -> tuple[bool, list[dict]]:
    keys = sorted(set(expected) | set(actual))
    mismatches = [
        {"key": k, "expected": expected.get(k), "actual": actual.get(k)}
        for k in keys if expected.get(k) != actual.get(k)
    ]
    return not mismatches, mismatches


def audit_basic_seed_replay(source: dict, p, source_path: str | None = None,
                            source_sha256: str | None = None) -> dict:
    """公開 seed から instance/session を作り直し、復元結果を比較する。"""
    if source.get("params") != estimate(p)["params"]:
        raise ValueError("source params が指定 preset と一致しない")
    seed = source.get("seed")
    sessions = source.get("sessions")
    if not isinstance(seed, int):
        raise ValueError("source に整数 seed がない")
    if not isinstance(sessions, int) or sessions < 1:
        raise ValueError("source に正の sessions がない")
    t0 = time.perf_counter()
    rng = random.Random(seed)
    stmt, wit = make_instance(p, rng)
    transcripts = gen_sessions(p, stmt, wit, sessions, rng)
    res = recover(p, stmt, transcripts)
    new_truth = compare_with_truth(res, wit)
    new_layers = [L.__dict__ for L in res.layers]
    layers_match, layer_mismatches = _compare_layers(
        source.get("recovery", {}).get("layers", []), new_layers)
    truth_match, truth_mismatches = _compare_truth(
        source.get("truth", {}), new_truth)
    checks_match, check_mismatches = _compare_checks(
        source.get("recovery", {}).get("checks", {}), res.checks)
    source_status = source.get("recovery", {}).get("status")
    witness_matches = bool(
        res.witness is not None
        and res.witness.f == wit.f
        and all(a == b for a, b in zip(res.witness.s, wit.s))
    )
    completed = source.get("completed", True)
    if not completed:
        conclusion = "source_incomplete"
    elif (layers_match and truth_match and checks_match and witness_matches
          and res.status == source_status):
        conclusion = "replayed_public_seed_to_witness"
    else:
        conclusion = "replay_mismatch"
    return {
        "source_path": source_path,
        "source_sha256": source_sha256,
        "source_completed": completed,
        "params": estimate(p)["params"],
        "seed": seed,
        "sessions": sessions,
        "regenerated_transcripts": len(transcripts),
        "source_recovery_status": source_status,
        "replayed_recovery_status": res.status,
        "layers_match": layers_match,
        "layer_mismatches": layer_mismatches,
        "truth_match": truth_match,
        "truth_mismatches": truth_mismatches,
        "checks_match": checks_match,
        "check_mismatches": check_mismatches,
        "witness_matches_recovered": witness_matches,
        "public_relation_holds": res.checks.get("relation_holds"),
        "transcripts_reproduced": res.checks.get("transcripts_reproduced"),
        "recovered_witness": _witness_summary(wit) if res.witness is not None else None,
        "truth": new_truth,
        "layers": new_layers,
        "conclusion": conclusion,
        "seconds": time.perf_counter() - t0,
        "uses_source_transcripts": False,
        "lattice_solver_used": False,
    }


def audit_cuda_seed_metadata(source: dict) -> dict | None:
    """CUDA 結果 JSON の rng メタデータを静的に監査する（GPU 実行なし）。"""
    rng = source.get("rng")
    if not isinstance(rng, dict):
        return None
    seed = source.get("seed")
    instance_seed = rng.get("instance_seed")
    rule = rng.get("session_seed_rule")
    projection = rng.get("projection")
    sessions = source.get("sessions")
    examples = []
    if isinstance(instance_seed, int) and isinstance(sessions, int):
        examples = [
            {"session_index": i, "session_seed": instance_seed + 1 + i}
            for i in range(min(3, sessions))
        ]
    seed_matches = instance_seed == seed
    complete = bool(seed_matches and rule and projection)
    return {
        "present": True,
        "source_seed": seed,
        "instance_seed": instance_seed,
        "session_seed_rule": rule,
        "projection": projection,
        "generator": rng.get("generator"),
        "numpy": rng.get("numpy"),
        "example_session_seeds": examples,
        "instance_seed_matches_source": seed_matches,
        "conclusion": (
            "cuda_rng_metadata_public_and_deterministic"
            if complete else "cuda_rng_metadata_incomplete"
        ),
        "note": "GPU kernel は再実行していない。静的なメタデータ監査のみ。",
    }


def run_harness_audit(source: dict, p, source_path: str | None = None,
                      source_sha256: str | None = None) -> dict:
    basic = audit_basic_seed_replay(source, p, source_path, source_sha256)
    cuda = audit_cuda_seed_metadata(source)
    return {
        "label": "experiment_harness_public_seed_replay",
        "paper_context": {
            "note": "CMNW24/MNO26 のプロトコル攻撃ではなく、実験ハーネスの漏洩監査。",
            "source_json_is_not_a_secret": True,
        },
        "source_path": source_path,
        "source_sha256": source_sha256,
        "preset": find_preset_for_params(source.get("params", {})),
        "basic_replay": basic,
        "cuda_seed_metadata": cuda,
        "leak": {
            "public_seed_replays_witness": (
                basic["conclusion"] == "replayed_public_seed_to_witness"
            ),
            "cuda_challenges_predictable_from_public_metadata": (
                cuda is not None
                and cuda["conclusion"] == "cuda_rng_metadata_public_and_deterministic"
            ),
        },
        "caveats": [
            "結果 JSON は再現性のために seed を公開しており、秘密として設計されていない。",
            "復元器 recover() に seed は渡していない。監査側が公開 seed から観測を作り直している。",
            "これは実験ハーネスの漏洩で、CMNW24/MNO26 の暗号学的 hiding の破りではない。",
            "CUDA 側はメタデータのみで、CuPy/CUDA kernel の再実行や packed challenge の再計算はしていない。",
            "seed は暗号学的乱数ではない。random.Random / NumPy PCG64 の再現性を利用している。",
        ],
    }


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        prog="cmnw24_recovery.harness_leak_audit",
        description="結果 JSON の公開 seed から witness を再生成できるか監査",
    )
    ap.add_argument("--source", default="results/scale_L9-r8-a3.json")
    ap.add_argument("--preset", help="params と一致するプリセット名（省略時は自動判定）")
    ap.add_argument("--out", help="結果 JSON（新規ファイルのみ）")
    a = ap.parse_args(argv)
    path = Path(a.source)
    source = json.loads(path.read_text(encoding="utf-8"))
    table = presets()
    preset = a.preset or find_preset_for_params(source.get("params", {}), table)
    if preset is None or preset not in table:
        raise SystemExit("params に対応する preset が見つからない。--preset を指定する")
    p = table[preset]
    t0 = time.perf_counter()
    result = run_harness_audit(source, p, str(path), _sha256_file(path))
    result["preset"] = preset
    result["run_info"] = {
        "argv": list(sys.argv[1:] if argv is None else argv),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "wall_seconds": time.perf_counter() - t0,
        "note": "CPU の seed replay 監査。ベンチマークではない。",
    }
    summary = {
        "preset": preset,
        "seed": result["basic_replay"]["seed"],
        "sessions": result["basic_replay"]["sessions"],
        "source_recovery_status": result["basic_replay"]["source_recovery_status"],
        "replayed_recovery_status": result["basic_replay"]["replayed_recovery_status"],
        "layers_match": result["basic_replay"]["layers_match"],
        "truth_match": result["basic_replay"]["truth_match"],
        "witness_matches_recovered": result["basic_replay"]["witness_matches_recovered"],
        "conclusion": result["basic_replay"]["conclusion"],
        "cuda_seed_metadata": (
            None if result["cuda_seed_metadata"] is None
            else result["cuda_seed_metadata"]["conclusion"]
        ),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    if a.out:
        B.write_new_json(Path(a.out), result)
        print(f"saved: {a.out}")


if __name__ == "__main__":
    main()
