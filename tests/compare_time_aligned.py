#!/usr/bin/env python3
"""Diagnostic: compare GPU SAC traces against reference outputs after
two-sample alignment.

The precomputed reference outputs use pre-update sampling, so candidate GPU
sample index i (i >= 2) corresponds to reference sample index i-2. This
script reports the remaining difference after that two-sample alignment. It
is diagnostic only; the full comparison in benchmark/COMPARISON.md uses
direct sample alignment and the configured FP32 error criteria.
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
    lines = [
        "# Time-Aligned GPU-vs-Reference Diagnostic (SAC)",
        "",
        "Diagnostic only. Candidate GPU sample index i is compared with "
        "reference sample index i-2 for i >= 2, accounting for the reference "
        "outputs' pre-update sampling convention. The full comparison in "
        "`benchmark/COMPARISON.md` uses direct sample alignment.",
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
    print("\n".join(lines))


if __name__ == "__main__":
    main()
