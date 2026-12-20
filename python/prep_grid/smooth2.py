"""Port of smooth2.m: running-mean 2-D smoothing with skewed ends."""
from __future__ import annotations

import numpy as np


def smooth2(matrixIn, Nr, Nc=None):
    """Port of smooth2.m.

    ``matrixIn`` is smoothed with a running mean of 2*Nr+1 points along the
    row dimension and 2*Nc+1 points along the column dimension (Nc defaults
    to Nr).  One-sided means are used near the boundaries.
    """
    matrixIn = np.asarray(matrixIn, dtype=float)
    if matrixIn.ndim != 2:
        raise ValueError("matrixIn must be 2-D")
    N = [int(Nr), int(Nr if Nc is None else Nc)]
    if np.ndim(Nr) != 0:
        raise ValueError("Nr must be a scalar")
    if np.ndim(N[1]) != 0:
        raise ValueError("Nc must be a scalar")
    if matrixIn.shape[0] == 0 or matrixIn.shape[1] == 0:
        return matrixIn.copy()

    out = matrixIn.copy()
    for dim in range(2):
        if dim == 1:
            matrixIn = out.T
            out = matrixIn.copy()
        # Original MATLAB logic transposes before processing dim==2.
        if dim == 1:
            cur_in = matrixIn
        else:
            cur_in = matrixIn
        n = N[dim]
        row, col = cur_in.shape
        if col <= 2 * n:
            raise ValueError("number of columns must be greater than 2*N")
        vectorOut = np.zeros(col)
        matrixOut = np.zeros((row, col))
        temp = np.zeros((2 * n + 1, col - 2 * n))
        # Temp row n (0-based) is the column-wise middle part of each row;
        # in MATLAB this assignment occurs once per matrix, then temp rows
        # are replaced inside the row loop.  Recreate row loop faithfully.
        for i in range(row):
            vectorIn = cur_in[i, :]
            for j in range(1, n + 1):
                vectorOut[j - 1] = np.mean(vectorIn[0:j + n])
                vectorOut[col - j] = np.mean(vectorIn[col - j - n:col])
                temp[j - 1, :] = vectorIn[j - 1:col - 2 * n + j - 1]
                temp[n + j, :] = vectorIn[n + j:col - n + j]
            temp[n, :] = vectorIn[n:col - n]
            vectorOut[n:col - n] = np.mean(temp, axis=0)
            matrixOut[i, :] = vectorOut
        out = matrixOut
    return out.T
