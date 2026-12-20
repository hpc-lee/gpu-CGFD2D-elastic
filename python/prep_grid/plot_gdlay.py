"""Port of plot_gdlay.m: plot .gdlay interfaces and interpolated grid slices."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_grid.gdlay_import import gdlay_import


def interpolate_grid(gd):
    """Construct the vertical grid interpolation used by plot_gdlay.m."""
    nx = gd["nx"]
    ni = gd["num_of_interfaces"]
    ncell = gd["num_of_cell_per_layer"]
    nz = int(np.sum(ncell)) + 1
    gx = np.zeros((nx, nz))
    gz = np.zeros((nx, nz))
    for n in range(ni - 1):
        k1 = 0 if n == 0 else int(np.sum(ncell[:n]))
        k2 = int(np.sum(ncell[:n + 1]))
        gx[:, k1] = gd["x2d"][:, n]
        gz[:, k1] = gd["z2d"][:, n]
        gx[:, k2] = gd["x2d"][:, n + 1]
        gz[:, k2] = gd["z2d"][:, n + 1]
        for kcell in range(1, ncell[n] + 1):
            L2 = (kcell - 1) / ncell[n]
            L1 = 1.0 - L2
            k = k1 + kcell - 1
            gx[:, k] = gx[:, k1] * L1 + gx[:, k2] * L2
            gz[:, k] = gz[:, k1] * L1 + gz[:, k2] * L2
    return gx, gz


def plot_gdlay(gdlay_file="random_topo.gdlay", save_dir=None):
    gd = gdlay_import(gdlay_file)
    x = gd["x2d"]
    z = gd["z2d"]
    fig1, ax1 = plt.subplots()
    for n in range(gd["num_of_interfaces"]):
        ax1.plot(x[:, n], z[:, n], label=f"interface {n + 1}")
    ax1.set_xlabel("X")
    ax1.set_ylabel("Z")
    ax1.set_title(f"grid layers of {gdlay_file}")
    ax1.legend()

    gx, gz = interpolate_grid(gd)
    fig2, ax2 = plt.subplots()
    for k in range(gz.shape[1]):
        ax2.plot(gx[:, k], gz[:, k], "k-", linewidth=0.5)
    ax2.set_xlabel("X")
    ax2.set_ylabel("Z")
    ax2.set_title("equal interpolated grid")
    if save_dir is not None:
        fig1.savefig(Path(save_dir) / "gdlay_interfaces.png", dpi=100)
        fig2.savefig(Path(save_dir) / "gdlay_grid.png", dpi=100)
    return gd, (fig1, ax1), (fig2, ax2)


if __name__ == "__main__":
    plot_gdlay()
    plt.show()
