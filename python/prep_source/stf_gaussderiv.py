"""Port of stf_gaussderiv.m: derivative of Gaussian wavelet."""
import numpy as np


def stf_gaussderiv(t, a, t0):
    t = np.asarray(t, dtype=float)
    s = np.zeros_like(t)
    idx = (t >= 0.0) & (t <= 2.0 * t0)
    dt = t[idx] - t0
    s[idx] = (np.exp(-dt ** 2 / (a ** 2)) / (np.sqrt(np.pi) * a)
              * (-2.0 * dt / a ** 2))
    return s


fun_gauss_deriv = stf_gaussderiv
