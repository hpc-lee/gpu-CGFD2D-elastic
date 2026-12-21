#!/usr/bin/env python3
"""Run all phase-2 media reference cases serially with the original CUDA
solver into benchmark/gpu_baseline/."""
from __future__ import annotations

import os
import shutil
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = os.path.join(REPO, "main")
CASES = os.path.join(REPO, "benchmark", "cases")
OUT = os.path.join(REPO, "benchmark", "gpu_baseline")
LOGS = os.path.join(REPO, "benchmark", "logs", "phase2")
GPU_ID = os.environ.get("GPU_ID", "0")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not os.path.exists(MAIN):
        raise SystemExit(f"GPU solver binary not found: {MAIN}")
    cases = sorted(
        d for d in os.listdir(CASES)
        if d.startswith("p2_") and os.path.isdir(os.path.join(CASES, d))
    )
    if argv:
        wanted = set(argv)
        cases = [c for c in cases if c in wanted]
    os.makedirs(LOGS, exist_ok=True)
    failed = []
    for case in cases:
        out_dir = os.path.join(OUT, case)
        if os.path.isdir(out_dir):
            shutil.rmtree(out_dir)
        os.makedirs(out_dir, exist_ok=True)
        cfg = os.path.join(CASES, case, "config.json")
        log = os.path.join(LOGS, case + ".log")
        print(f"=== {case}", flush=True)
        with open(log, "w") as f:
            proc = subprocess.run(
                [MAIN, os.path.relpath(cfg, REPO), GPU_ID],
                cwd=REPO, stdout=f, stderr=subprocess.STDOUT,
            )
        if proc.returncode != 0:
            print(f"FAILED {case}, exit={proc.returncode}; see {log}")
            failed.append(case)
    if failed:
        print(f"{len(failed)} failed: {failed}")
        return 1
    print(f"all {len(cases)} phase2 GPU baseline cases completed serially")
    return 0


if __name__ == "__main__":
    sys.exit(main())
