"""Port of stf_gauss.m: Gaussian wavelet on 0 <= t <= 2*t0."""
import numpy as np


def stf_gauss(t, a, t0):
    t = np.asarray(t, dtype=float)
    s = np.zeros_like(t)
    idx = (t >= 0.0) & (t <= 2.0 * t0)
    s[idx] = (np.exp(-(t[idx] - t0) ** 2 / (a ** 2))
              / (np.sqrt(np.pi) * a))
    return s


fun_gauss = stf_gauss
