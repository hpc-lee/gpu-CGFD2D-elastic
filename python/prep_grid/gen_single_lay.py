"""Generate a single-layer interface example (port of gen_single_lay.m)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_grid.gdlay_export import gdlay_export


def build_model():
    nghost = 3
    nx = 306
    x0 = 0.0
    dx = 100.0
    x1d = np.arange(nx) * dx + x0 - nghost * dx
    topo = np.array([np.sin(i * np.pi / nx) * 100.0 for i in range(nx)])
    num_of_interfaces = 2
    num_of_cell_per_layer = [350]
    dz_is_equal_of_layer = [1]
    avg_dz_of_layer = [100.0]
    z_of_interfaces = np.zeros(num_of_interfaces)
    z_of_interfaces[-1] = 0.0
    for ilay in range(num_of_interfaces - 2, -1, -1):
        z_of_interfaces[ilay] = (
            z_of_interfaces[ilay + 1]
            - avg_dz_of_layer[ilay] * num_of_cell_per_layer[ilay]
        )
    x2d = np.zeros((nx, num_of_interfaces))
    z2d = np.zeros((nx, num_of_interfaces))
    x2d[:, :] = x1d[:, None]
    z2d[:, num_of_interfaces - 1] = topo
    for ilay in range(num_of_interfaces - 2, -1, -1):
        z2d[:, ilay] = z_of_interfaces[ilay]
    return (num_of_interfaces, nx, num_of_cell_per_layer,
            dz_is_equal_of_layer, x2d, z2d)


def main(gdlay_file="random_topo_single.gdlay"):
    ni, nx, ncell, dzeq, x2d, z2d = build_model()
    fig, ax = plt.subplots()
    for n in range(ni):
        ax.plot(x2d[:, n], z2d[:, n], "k-")
    ax.set_xlabel("X axis m")
    ax.set_ylabel("Z axis m")
    gdlay_export(gdlay_file, ni, nx, ncell, dzeq, x2d, z2d)
    return gdlay_file


if __name__ == "__main__":
    print(f"wrote {main()}")
