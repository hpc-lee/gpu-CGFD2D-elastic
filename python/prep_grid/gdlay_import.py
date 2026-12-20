"""Port of gdlay_import.m: read a 2-D interface .gdlay file."""
from __future__ import annotations

import numpy as np


def _read_tokens(fname):
    with open(fname, "r") as f:
        lines = [ln for ln in f if not ln.lstrip().startswith("#")]
    return " ".join(lines).split()


def gdlay_import(gdlay_file):
    tok = _read_tokens(gdlay_file)
    p = 0

    def next_int():
        nonlocal p
        v = int(tok[p])
        p += 1
        return v

    def next_float():
        nonlocal p
        v = float(tok[p])
        p += 1
        return v

    ni = next_int()
    ncell = np.array([next_int() for _ in range(ni - 1)], dtype=int)
    dzeq = np.array([next_int() for _ in range(ni - 1)], dtype=int)
    nx = next_int()
    need = 2 * nx * ni
    if len(tok) - p < need:
        raise ValueError(f"{gdlay_file}: insufficient data")
    vals = np.array([next_float() for _ in range(need)], dtype=float)
    arr = vals.reshape(ni, nx, 2).transpose(1, 0, 2)
    return {
        "num_of_interfaces": ni,
        "num_of_cell_per_layer": ncell,
        "dz_is_equal_of_layer": dzeq,
        "nx": nx,
        "x2d": arr[:, :, 0].copy(),
        "z2d": arr[:, :, 1].copy(),
    }
