"""Generate a 3D source example using discrete STF values (port of gen_src_stfvalue.m)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_source.src_export import src_export
from prep_source.stf_ricker import stf_ricker


def build_src():
    src = {}
    src["evtnm"] = "event_3moment_discrete"
    src["number_of_source"] = 3
    src["stf_is_discrete"] = 1
    src["stf_time_length"] = 0.0
    src["stf_dt"] = 0.02
    src["stf_nt"] = 51
    src["cmp_fi_mij"] = 2
    src["mechansim_type"] = 0
    src["loc_coord_type"] = 1
    src["loc_3dim"] = 0
    src["x_coord"] = np.array([1000.0, 2000.0, 3000.0])
    src["y_coord"] = np.array([2200.0, 3050.0, 5000.0])
    src["z_coord"] = np.array([-3200.0, -2300.0, -1000.0])
    src["t_start"] = np.array([1.0, 0.0, 2.0])

    fc = [2.0, 2.0, 2.0]
    t0 = [0.5, 0.5, 0.5]
    mxx, myy, mzz = 1e16, 1e16, 1e16
    myz, mxz, mxy = 0.0, 0.0, 0.0

    nt = src["stf_nt"]
    ns = src["number_of_source"]
    Mxx = np.zeros((nt, ns))
    Myy = np.zeros((nt, ns))
    Mzz = np.zeros((nt, ns))
    Myz = np.zeros((nt, ns))
    Mxz = np.zeros((nt, ns))
    Mxy = np.zeros((nt, ns))
    for is_ in range(ns):
        for it in range(nt):
            t = it * src["stf_dt"]
            s = float(stf_ricker(t, fc[is_], t0[is_]))
            Mxx[it, is_] = mxx * s
            Myy[it, is_] = myy * s
            Mzz[it, is_] = mzz * s
            Myz[it, is_] = myz * s
            Mxz[it, is_] = mxz * s
            Mxy[it, is_] = mxy * s
    src.update(Mxx=Mxx, Myy=Myy, Mzz=Mzz, Myz=Myz, Mxz=Mxz, Mxy=Mxy)
    return src


def main(fnm="event_3moment_discrete.src"):
    return src_export(fnm, build_src())


if __name__ == "__main__":
    print(f"wrote {main()}")
