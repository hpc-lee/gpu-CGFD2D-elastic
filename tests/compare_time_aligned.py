#!/usr/bin/env python3
"""Diagnostic: compare GPU SAC traces against CPU baseline after removing the
GPU driver's two-sample output latency.

The original CUDA driver samples w_end before the RK update and swaps
w_pre/w_end at the end of each time step, so GPU sample index i (i >= 2)
corresponds to CPU sample index i-2.  This script quantifies the remaining
difference after that 2-sample alignment.  It is diagnostic only; the
official GPU-vs-CPU comparison is in benchmark/COMPARISON.md and uses raw
sample alignment as required by the unified FP32 error criteria.
"""
from __future__ import annotations

import glob
import math
import os
import re
import sys

import numpy as np
from netCDF4 import Dataset

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "python"))
from saclab.rsac import rsac  # noqa: E402


def read_trace(path):
    rec = rsac(path)
    return np.asarray(rec.data, dtype=np.float64)


def main():
    ref_root = "/data/lihl/code/CGFD2D-elastic/benchmark/output"
    gpu_root = os.path.join(REPO, "benchmark", "gpu_baseline")
    out_path = os.path.join(REPO, "benchmark", "ALIGNED_DIAGNOSTIC.md")
    lines = [
        "# Time-Aligned GPU-vs-CPU Diagnostic (SAC)",
        "",
        "Diagnostic only. GPU sample index i is compared with CPU sample "
        "index i-2 for i >= 2, matching the CUDA driver's pre-RK sampling "
        "and w_pre/w_end swap order. The official comparison in "
        "`COMPARISON.md` uses raw sample alignment.",
        "",
        "| Case | Group/component | max_abs/max|ref| | rel_L2 |",
        "|---|---|---|---|",
    ]
    for case in sorted(os.listdir(ref_root)):
        if not case.startswith("b0"):
            continue
        rd = os.path.join(ref_root, case)
        gd = os.path.join(gpu_root, case)
        if not os.path.isdir(gd):
            continue
        stats = {}
        for fn in sorted(os.path.basename(p)
                         for p in glob.glob(os.path.join(rd, "*.sac"))):
            parts = fn[:-4].split(".")
            comp = parts[-1]
            grp = ("line" if any(re.match(r"^no\d+$", p) for p in parts[:-1])
                   else "station")
            a = read_trace(os.path.join(rd, fn))
            b = read_trace(os.path.join(gd, fn))
            d = b[2:] - a[:-2]
            r = a[:-2]
            st = stats.setdefault((grp, comp), [0.0, 0.0, 0.0, 0.0])
            st[0] = max(st[0], float(np.max(np.abs(d))))
            st[1] = max(st[1], float(np.max(np.abs(r))))
            st[2] += float(np.sum(d * d))
            st[3] += float(np.sum(r * r))
        # One row per group/component; report worst component per group.
        for grp in ("station", "line"):
            worst = None
            for (g, c), (ma, mr, se, sr) in stats.items():
                if g != grp:
                    continue
                m = ma / mr if mr > 0 else 0.0
                l2 = math.sqrt(se / sr) if sr > 0 else 0.0
                key = max(m, l2)
                if worst is None or key > worst[0]:
                    worst = (key, c, m, l2)
            if worst is not None:
                _, c, m, l2 = worst
                lines.append(
                    f"| {case} | {grp}/{c} | {m:.6e} | {l2:.6e} |"
                )
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", out_path)


if __name__ == "__main__":
    main()
