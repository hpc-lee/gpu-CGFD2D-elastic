"""Port of stf_ricker.m: Ricker wavelet (MATLAB prep_source convention)."""
import numpy as np


def stf_ricker(t, fc, t0):
    t = np.asarray(t, dtype=float)
    f0 = np.sqrt(np.pi) / 2.0
    u = (t - t0) * 2.0 * np.pi * fc
    return (u ** 2.0 / 4.0 - 0.5) * np.exp(-u ** 2.0 / 4.0) * f0


# MATLAB function name was stf_ricker; keep alias for direct translation code.
fun_ricker = stf_ricker
