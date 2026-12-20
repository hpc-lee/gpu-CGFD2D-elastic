"""Port of src_export.m: export a point-source model to a .src file.

The original MATLAB routine writes the legacy three-dimensional source-file
layout (x, y, z; force Fx, Fy, Fz; moment tensor Mxx, Myy, Mzz, Myz, Mxz, Mxy
or strike/dip/rake + mu/D/A).  That layout is reproduced by default.

For the 2D GPU solver's .src reader, pass ``src['dim'] = 2`` to write the
two-dimensional layout (x, z; force Fx, Fz; moment Mxx, Mzz, Mxz).
"""
from __future__ import annotations

import numpy as np


def _g(v) -> str:
    return f"{float(v):.10g}"


def _arr_2d(src, key, nsrc, nt):
    """Get array shaped (nt, nsrc) from possibly 1-D/2-D input."""
    if key not in src or src[key] is None:
        return np.zeros((nt, nsrc), dtype=float)
    a = np.asarray(src[key], dtype=float)
    if a.ndim == 0:
        return np.full((nt, nsrc), float(a))
    if a.ndim == 1:
        if nsrc == 1 and a.size == nt:
            return a.reshape(nt, 1)
        if nt == 1 and a.size == nsrc:
            return a.reshape(1, nsrc)
        if a.size == nsrc:
            return np.tile(a.reshape(1, nsrc), (nt, 1))
        if a.size == nt:
            return np.tile(a.reshape(nt, 1), (1, nsrc))
    if a.shape == (nt, nsrc):
        return a
    if a.shape == (nsrc, nt):
        return a.T
    return np.broadcast_to(a, (nt, nsrc))


def src_export(fnm_ou, src):
    """Write source model ``src`` to ``fnm_ou`` (MATLAB src_export port)."""
    evtnm = str(src["evtnm"])
    nsrc = int(src["number_of_source"])
    stf_discrete = int(src.get("stf_is_discrete", 0))
    stf_len = float(src.get("stf_time_length", 0.0))
    stf_dt = float(src.get("stf_dt", 0.0))
    stf_nt = int(src.get("stf_nt", 1))
    cmp = int(src.get("cmp_fi_mij", 1))
    mech = int(src.get("mechansim_type", 0))
    is_coord = int(src.get("loc_coord_type", 1))
    is_depth = int(src.get("loc_3dim", 0))
    dim = int(src.get("dim", 3))
    if dim not in (2, 3):
        raise ValueError(f"unsupported source dimension: {dim}")

    x = _arr_2d(src, "x_coord", nsrc, 1)[0]
    z = _arr_2d(src, "z_coord", nsrc, 1)[0]
    y = _arr_2d(src, "y_coord", nsrc, 1)[0] if dim == 3 else None
    tstart = _arr_2d(src, "t_start", nsrc, 1)[0]

    nt = 1 if stf_discrete == 0 else stf_nt
    fx = _arr_2d(src, "Fx", nsrc, nt)
    fz = _arr_2d(src, "Fz", nsrc, nt)
    fy = _arr_2d(src, "Fy", nsrc, nt) if dim == 3 else None
    mxx = _arr_2d(src, "Mxx", nsrc, nt)
    mzz = _arr_2d(src, "Mzz", nsrc, nt)
    mxz = _arr_2d(src, "Mxz", nsrc, nt)
    if dim == 3:
        myy = _arr_2d(src, "Myy", nsrc, nt)
        myz = _arr_2d(src, "Myz", nsrc, nt)
        mxy = _arr_2d(src, "Mxy", nsrc, nt)
        strike = _arr_2d(src, "strike", nsrc, nt)
        dip = _arr_2d(src, "dip", nsrc, nt)
        rake = _arr_2d(src, "rake", nsrc, nt)
        mu = _arr_2d(src, "mu", nsrc, nt)
        D = _arr_2d(src, "D", nsrc, nt)
        A = _arr_2d(src, "A", nsrc, nt)

    stf_names = src.get("stf_name", ["ricker"] * nsrc)
    if isinstance(stf_names, str):
        stf_names = [stf_names] * nsrc
    coefs = np.asarray(src.get("stf_coefs",
                                np.zeros((10, nsrc), dtype=float)),
                       dtype=float)
    if coefs.ndim == 1:
        if nsrc == 1:
            coefs = coefs.reshape(-1, 1)
        else:
            coefs = coefs.reshape(nsrc, -1).T
    if coefs.shape[0] == nsrc and coefs.shape[1] == 10:
        coefs = coefs.T
    if coefs.shape[0] < 10:
        pad = np.zeros((10, coefs.shape[1]))
        pad[:coefs.shape[0], :] = coefs
        coefs = pad

    def cmp_tokens(i, it):
        vals = []
        if cmp != 2:
            if dim == 3:
                vals.extend([fx[it, i], fy[it, i], fz[it, i]])
            else:
                vals.extend([fx[it, i], fz[it, i]])
        if cmp >= 2:
            if mech == 0:
                if dim == 3:
                    vals.extend([mxx[it, i], myy[it, i], mzz[it, i],
                                 myz[it, i], mxz[it, i], mxy[it, i]])
                else:
                    vals.extend([mxx[it, i], mzz[it, i], mxz[it, i]])
            else:
                if dim == 3:
                    vals.extend([strike[it, i], dip[it, i], rake[it, i],
                                 mu[it, i], D[it, i], A[it, i]])
                else:
                    vals.extend([strike[it, i], dip[it, i], rake[it, i],
                                 mu[it, i], D[it, i], A[it, i]])
        return " ".join(_g(v) for v in vals)

    with open(fnm_ou, "w") as fid:
        fid.write(evtnm + "\n")
        fid.write(f"{nsrc}\n")
        if stf_discrete == 0:
            fid.write(f"0 {_g(stf_len)}\n")
        else:
            fid.write(f"1 {_g(stf_dt)} {stf_nt}\n")
        fid.write(f"{cmp} {mech}\n")
        fid.write(f"{is_coord} {is_depth}\n")
        for i in range(nsrc):
            if dim == 3:
                fid.write(
                    f"{_g(x[i])} {_g(y[i])} {_g(z[i])}\n")
            else:
                fid.write(f"{_g(x[i])} {_g(z[i])}\n")

        if stf_discrete == 0:
            for i in range(nsrc):
                name = str(stf_names[i]).strip()
                cvals = " ".join(_g(v) for v in coefs[:, i])
                fid.write(f"{_g(tstart[i])} {name} {cvals}\n")
                fid.write(cmp_tokens(i, 0) + "\n")
        else:
            for i in range(nsrc):
                fid.write(f"{_g(tstart[i])}\n")
                for it in range(nt):
                    fid.write(cmp_tokens(i, it) + "\n")
    return fnm_ou
