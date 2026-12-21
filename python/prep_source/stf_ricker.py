"""Ricker wavelet."""
import numpy as np


def stf_ricker(t, fc, t0):
    t = np.asarray(t, dtype=float)
    f0 = np.sqrt(np.pi) / 2.0
    u = (t - t0) * 2.0 * np.pi * fc
    return (u ** 2.0 / 4.0 - 0.5) * np.exp(-u ** 2.0 / 4.0) * f0


# Keep the alternative function name as a compatibility alias.
fun_ricker = stf_ricker
