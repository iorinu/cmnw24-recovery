"""Table5-inspired CUDA resource plan と bounded runner。"""
from __future__ import annotations

import hashlib
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

from .cuda_experiments import memory_plan, run_cuda, validate_table5_recovery_runs
from .table5_profile import l25_profile, tiny_profile
from .table5_protocol import ring_params


ROOT = Path(__file__).resolve().parent.parent


def table5_memory_plan(profile, sessions):
    profile.validate()
    if type(sessions) is not int or sessions < 1:
        raise ValueError("sessions must be a positive integer")
    return memory_plan(ring_params(profile), sessions)


def _validate(profile, seed, sessions, seconds, mem_gb, gpu_gb, out, pilot):
    profile.validate()
    if type(seed) is not int or seed < 0:
        raise ValueError("seed must be a non-negative integer")
    if type(sessions) is not int or sessions < 1 or (pilot and sessions > 3):
        raise ValueError("pilot sessions must be 1..3" if pilot else "sessions must be positive")
    if not all(math.isfinite(v) and v > 0 for v in (seconds, mem_gb, gpu_gb)):
        raise ValueError("resource budgets must be finite and positive")
    path = Path(out).resolve()
    progress = Path(str(path) + ".progress.jsonl")
    if ROOT not in path.parents or path.exists() or progress.exists() or not path.parent.is_dir():
        raise ValueError("output must be a new path in an existing repository directory")
    p = ring_params(profile)
    p.require_capacity()
    if not all(p.checks().values()):
        raise ValueError("ring parameter checks failed")
    plan = table5_memory_plan(profile, max(sessions, p.r0*p.r1+2) if pilot else sessions)
    if plan["host_peak_bytes"] > mem_gb*2**30 or plan["gpu_peak_bytes"] > gpu_gb*2**30:
        raise ValueError("predicted memory exceeds explicit budget")
    return p, path


def _source_manifest():
    files = sorted(str(path.relative_to(ROOT)) for package in ("cmnw24_ring", "cmnw24_recovery")
                   for path in (ROOT / package).glob("*.py"))
    files += ["pyproject.toml", "uv.lock"]
    return {"sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in files},
            "dirty_before_launch": subprocess.run(["git", "status", "--porcelain"], cwd=ROOT,
                check=True, capture_output=True, text=True).stdout.splitlines()}


def run_table5_cuda(profile, seed, sessions, seconds, mem_gb, gpu_gb, out, pilot=False):
    p, path = _validate(profile, seed, sessions, seconds, mem_gb, gpu_gb, out, pilot)
    def full_gate(result, stmt, transcripts, engine):
        validate_table5_recovery_runs(result["recover_runs"])
        for row in result["recover_runs"]:
            if row["name"] in ("exactly_r0r1", "all_plus_tampered"):
                if row["checks"].get("bridge_public") is not True or row["checks"].get("bridge_statement_binding") is not True:
                    raise ValueError("Table5 full gate: bridge checks failed")
                if not all(row["truth"].get(key) is True for key in ("s1", "s2", "f")):
                    raise ValueError("Table5 full gate: truth mismatch")
                if row["name"] == "all_plus_tampered" and row["rejected"] != [0]:
                    raise ValueError("Table5 full gate: tampered observation was not excluded")
        result["table5_bridge_gate"] = True

    try:
        total_ram = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (AttributeError, OSError, ValueError):
        total_ram = None
    metadata = {**profile.metadata(), "source_manifest": _source_manifest(),
                "source_manifest_scope": "top-level Python modules in cmnw24_ring and cmnw24_recovery, pyproject.toml, and uv.lock",
                "capture_time_unix": time.time(),
                "host": {"platform": platform.platform(), "machine": platform.machine(),
                         "cpu_count": os.cpu_count(), "total_ram_bytes": total_ram},
                "git_head": subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT,
                    check=True, capture_output=True, text=True).stdout.strip(),
                "git_branch": subprocess.run(["git", "branch", "--show-current"], cwd=ROOT,
                    check=True, capture_output=True, text=True).stdout.strip()}
    from .table5_packed import Table5PackedProtocol
    result = run_cuda(p, seed, sessions, seconds, mem_gb, gpu_gb, str(path), pilot,
                      protocol_factory=lambda _p, notify: Table5PackedProtocol(profile, notify=notify),
                      instance_factory=lambda engine, s: engine.make_table5_instance(s),
                      metadata=metadata,
                      extra_full_gate=full_gate)
    return result


def run_table5_tiny(seed, seconds, mem_gb, gpu_gb, out):
    return run_table5_cuda(tiny_profile(), seed, tiny_profile().K+2, seconds, mem_gb, gpu_gb, out)
