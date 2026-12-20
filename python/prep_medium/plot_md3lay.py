"""Port of plot_md3lay.m: plot elevations and a property of a .md3lay model."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_medium.media_io3d import read_md3lay


def plot_md3lay(filename="can4_vp.md3lay", save_dir=None):
    md = read_md3lay(filename)
    xvec = np.arange(md["nx"]) * md["dx"] + md["x0"]
    yvec = np.arange(md["ny"]) * md["dy"] + md["y0"]
    X, Y = np.meshgrid(xvec, yvec)

    fig1 = plt.figure()
    ax1 = fig1.add_subplot(111, projection="3d")
    for n in range(md["num_of_intfce"]):
        Z = md["elev"][n].T
        ax1.plot_surface(X, Y, Z, linewidth=0, antialiased=True)
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_title("elevation of each interfaces")

    fig2 = plt.figure()
    ax2 = fig2.add_subplot(111, projection="3d")
    prop = "val" if "val" in md else "Vp"
    for n in range(md["num_of_intfce"]):
        Z = md["elev"][n].T
        C = md[prop][n].T
        ax2.plot_surface(X, Y, Z, facecolors=plt.cm.viridis(
            (C - C.min()) / max(C.max() - C.min(), 1e-30)
        ) if C.max() > C.min() else None)
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title(f"{prop} of each interfaces")
    if save_dir is not None:
        fig1.savefig(Path(save_dir) / "md3lay_elev.png", dpi=100)
        fig2.savefig(Path(save_dir) / "md3lay_prop.png", dpi=100)
    return md, (fig1, fig2)


if __name__ == "__main__":
    plot_md3lay(sys.argv[1] if len(sys.argv) > 1 else "can4_vp.md3lay")
    plt.show()
