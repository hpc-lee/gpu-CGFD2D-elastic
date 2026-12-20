#!/usr/bin/env python3
"""Run all GPU baseline cases b01-b09 serially into benchmark/gpu_baseline/."""
from __future__ import annotations

import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = os.path.join(REPO, "main")
CASES = os.path.join(REPO, "benchmark", "cases")
OUT = os.path.join(REPO, "benchmark", "gpu_baseline")
LOGS = os.path.join(REPO, "benchmark", "logs")
GPU_ID = os.environ.get("GPU_ID", "0")


def main():
    if not os.path.exists(MAIN):
        raise SystemExit(f"GPU solver binary not found: {MAIN}")
    cases = sorted(
        d for d in os.listdir(CASES)
        if d.startswith("b0") and os.path.isdir(os.path.join(CASES, d))
    )
    for case in cases:
        out_dir = os.path.join(OUT, case)
        os.makedirs(out_dir, exist_ok=True)
        cfg = os.path.join(CASES, case, "config.json")
        os.makedirs(LOGS, exist_ok=True)
        log = os.path.join(LOGS, case + ".log")
        print(f"=== {case}", flush=True)
        with open(log, "w") as f:
            proc = subprocess.run(
                [MAIN, os.path.relpath(cfg, REPO), GPU_ID],
                cwd=REPO, stdout=f, stderr=subprocess.STDOUT,
            )
        if proc.returncode != 0:
            print(f"FAILED {case}, exit={proc.returncode}; see {log}")
            return 1
    print("all GPU baseline cases completed serially")
    return 0


if __name__ == "__main__":
    sys.exit(main())
