"""Port of plot_md3grd.m: plot slices/layers of a legacy .md3grd model."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_medium.media_io3d import read_md3grd


def plot_md3grd(fnm="topolay_el_iso.md3grd", save_dir=None):
    md = read_md3grd(fnm)
    xvec = np.arange(md["nx"]) * md["dx"] + md["x0"]
    yvec = np.arange(md["ny"]) * md["dy"] + md["y0"]
    X, Y = np.meshgrid(xvec, yvec)
    i_slice = min(int(round(md["nx"] / 2.0)), md["nx"] - 1)
    j_slice = min(int(round(md["ny"] / 2.0)), md["ny"] - 1)

    fig1 = plt.figure()
    ax1 = fig1.add_subplot(111, projection="3d")
    prop = "val" if "val" in md else "Vp"
    for n in range(md["num_of_intfce"]):
        for k in range(md["num_of_point_per_lay"][n]):
            elev = md["elev"][n][:, :, k].T
            val = md[prop][n][:, :, k].T
            fc = plt.cm.viridis((val - val.min()) /
                                max(val.max() - val.min(), 1e-30))
            ax1.plot_surface(X, Y, elev, facecolors=fc, linewidth=0,
                             antialiased=True)
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.set_title(prop)

    fig2 = plt.figure()
    ax2 = fig2.add_subplot(111, projection="3d")
    for n in range(md["num_of_intfce"]):
        elev = md["elev"][n][:, :, 0].T
        val = md[prop][n][:, :, 0].T
        fc = plt.cm.viridis((val - val.min()) /
                            max(val.max() - val.min(), 1e-30))
        ax2.plot_surface(X, Y, elev, facecolors=fc, linewidth=0,
                         antialiased=True)
    ax2.set_xlabel("x")
    ax2.set_ylabel("y")
    ax2.set_title(f"{prop} at top of each layers")
    if save_dir is not None:
        fig1.savefig(Path(save_dir) / "md3grd_slice.png", dpi=100)
        fig2.savefig(Path(save_dir) / "md3grd_layers.png", dpi=100)
    return md, (fig1, fig2)


if __name__ == "__main__":
    plot_md3grd(sys.argv[1] if len(sys.argv) > 1 else "topolay_el_iso.md3grd")
    plt.show()
