"""Generate a multi-layer interface example (port of gen_multi_lay.m).

The original MATLAB script built a 3-D random Gaussian surface and used the
legacy 3-D gdlay interface (which was inconsistent with gdlay_export.m).
This port keeps the same random-surface construction and layer parameters,
uses a vertical x-z slice through the centre of the surface, and exports a
working 2-D .gdlay file via gdlay_export, matching the 2-D C solver format.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_grid.gdlay_export import gdlay_export
from prep_grid.smooth2 import smooth2


def build_model(seed=None):
    rng = np.random.default_rng(seed)
    nghost = 3
    nx = 126
    ny = 106
    x0 = 0.0
    y0 = 0.0
    dx = 100.0
    dy = 100.0
    x1d = np.arange(nx) * dx + x0 - nghost * dx
    y1d = np.arange(ny) * dy + y0 - nghost * dy

    # random Gaussian-filtered surface (same construction as MATLAB)
    N = (nx, ny)
    F = 10.0
    X, Y = np.meshgrid(np.arange(1, N[0] + 1),
                       np.arange(1, N[1] + 1), indexing="ij")
    i = np.minimum(X - 1, N[0] - X + 1)
    j = np.minimum(Y - 1, N[1] - Y + 1)
    H = np.exp(-0.5 * (i ** 2 + j ** 2) / F ** 2)
    Z = np.real(np.fft.ifft2(H * np.fft.fft2(rng.standard_normal(N)))) * 1e3
    free_topo = Z

    num_of_interfaces = 4
    num_of_cell_per_layer = [43, 10, 10]
    dz_is_equal_of_layer = [1, 0, 1]
    avg_dz_of_layer = [100.0, 75.0, 50.0]
    smooth_length = [20, 5, 1, 1]

    z_of_interfaces = np.zeros(num_of_interfaces)
    z_of_interfaces[-1] = 0.0
    for ilay in range(num_of_interfaces - 2, -1, -1):
        z_of_interfaces[ilay] = (
            z_of_interfaces[ilay + 1]
            - avg_dz_of_layer[ilay] * num_of_cell_per_layer[ilay]
        )

    # Keep the same (nx, ny) surface; export its central x-z slice.
    jmid = ny // 2
    x2d = np.zeros((nx, num_of_interfaces))
    z2d = np.zeros((nx, num_of_interfaces))
    for n in range(num_of_interfaces):
        x2d[:, n] = x1d
    z2d[:, num_of_interfaces - 1] = free_topo[:, jmid]
    for ilay in range(num_of_interfaces - 2, -1, -1):
        topo = smooth2(free_topo, smooth_length[ilay])
        z2d[:, ilay] = topo[:, jmid] + z_of_interfaces[ilay]
    return (num_of_interfaces, nx, num_of_cell_per_layer,
            dz_is_equal_of_layer, x2d, z2d, x1d, y1d)


def main(gdlay_file="random_topo.gdlay", seed=None):
    ni, nx, ncell, dzeq, x2d, z2d, x1d, y1d = build_model(seed=seed)
    fig, ax = plt.subplots()
    for n in range(ni):
        ax.plot(x2d[:, n], z2d[:, n], "k-")
    ax.set_xlabel("X axis m")
    ax.set_ylabel("Z axis m")
    gdlay_export(gdlay_file, ni, nx, ncell, dzeq, x2d, z2d)
    return gdlay_file


if __name__ == "__main__":
    print(f"wrote {main()}")
