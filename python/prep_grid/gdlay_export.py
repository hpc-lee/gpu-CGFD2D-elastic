"""Port of gdlay_export.m: export 2-D interface geometry to a .gdlay file."""
from __future__ import annotations

import numpy as np


def gdlay_export(gdlay_file, num_of_interfaces, nx,
                 num_of_cell_per_layer, dz_is_equal_of_layer, x2d, z2d):
    num_of_interfaces = int(num_of_interfaces)
    nx = int(nx)
    ncell = np.asarray(num_of_cell_per_layer, dtype=int).ravel()
    dzeq = np.asarray(dz_is_equal_of_layer, dtype=int).ravel()
    x2d = np.asarray(x2d, dtype=float)
    z2d = np.asarray(z2d, dtype=float)
    if x2d.shape != (nx, num_of_interfaces):
        if x2d.shape == (num_of_interfaces, nx):
            x2d = x2d.T
            z2d = z2d.T
        else:
            raise ValueError(
                f"x2d/z2d shape must be ({nx}, {num_of_interfaces})"
            )
    if z2d.shape != (nx, num_of_interfaces):
        raise ValueError(
            f"z2d shape must be ({nx}, {num_of_interfaces})"
        )
    if ncell.size != num_of_interfaces - 1:
        raise ValueError("num_of_cell_per_layer length must be NI-1")
    if dzeq.size != num_of_interfaces - 1:
        raise ValueError("dz_is_equal_of_layer length must be NI-1")

    with open(gdlay_file, "w") as fid:
        fid.write(f"{num_of_interfaces:6d}\n")
        fid.write("".join(f" {v:6d}" for v in ncell) + "\n")
        fid.write("".join(f" {v:6d}" for v in dzeq) + "\n")
        fid.write(f"{nx:6d} \n")
        for n in range(num_of_interfaces):
            for i in range(nx):
                fid.write(f"{x2d[i, n]:12.2f} {z2d[i, n]:12.2f}\n")
    return gdlay_file
