"""Port of stf_rickerderiv.m: derivative of Ricker wavelet."""
import numpy as np


def stf_rickerderiv(t, fc, t0):
    t = np.asarray(t, dtype=float)
    f0 = np.sqrt(np.pi) / 2.0
    u = (t - t0) * 2.0 * np.pi * fc
    return (u * (1.5 - u ** 2.0 / 4.0)
            * np.exp(-u ** 2.0 / 4.0) * f0 * np.pi * fc)


fun_ricker_deriv = stf_rickerderiv
