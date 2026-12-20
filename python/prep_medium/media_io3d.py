"""Read/write legacy 3-D structure media files (.md3lay / .md3grd).

This is a Python port of md3lay_export.m, md3lay_import.m, md3grd_export.m
and md3grd_import.m from example/prep_medium.  The 2-D solver used by this
repository reads the 2-D formats implemented in media_io.py; these helpers
preserve the full functionality of the legacy 3-D MATLAB scripts.

Data model (dict mirroring the MATLAB struct/cell arrays):
  media_type        : str
  num_of_intfce     : int  (number of interfaces/layers)
  nx, ny            : int  (sampling points along x and y)
  x0, y0, dx, dy    : float
  elev              : list of NI arrays, shape (nx, ny)
  <prop>            : list of NI arrays, shape (nx, ny)
  <prop>_coef/pow   : for md3lay only, list of NI arrays, shape (nx, ny)

For md3grd:
  num_of_point_per_lay : list of int (length NI)
  elev, <prop>         : list of NI arrays, shape (nx, ny, npoints_layer)
"""
from __future__ import annotations

import numpy as np

# Property names in the exact export order of md3lay_export.m / md3grd_export.m.
LAYER_PROPS = {
    "one_component": ["val"],
    "acoustic_isotropic": ["density", "Vp"],
    "elastic_isotropic": ["density", "Vp", "Vs"],
    "elastic_vti_prem": ["density", "Vph", "Vpv", "Vsh", "Vsv", "eta"],
    "elastic_vti_thomsen": ["density", "Vpv", "Vsv", "epsilon", "delta", "gamma"],
    "elastic_vti_cij": ["density", "C11", "C33", "C55", "C66", "C13"],
    "elastic_tti_thomsen": [
        "density", "Vpv", "Vsv", "epsilon", "delta", "gamma", "azimuth", "dip",
    ],
    "elastic_tti_bond": [
        "density", "C11", "C33", "C55", "C66", "C13", "azimuth", "dip",
    ],
    "elastic_aniso_cij": [
        "density",
        "C11", "C12", "C13", "C14", "C15", "C16",
        "C22", "C23", "C24", "C25", "C26",
        "C33", "C34", "C35", "C36",
        "C44", "C45", "C46",
        "C55", "C56", "C66",
    ],
}

GRID_PROPS = {k: list(v) for k, v in LAYER_PROPS.items()}


def _g(v) -> str:
    return f"{float(v):.10g}"


def _read_tokens(fname):
    with open(fname, "r") as f:
        lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]
    return " ".join(lines).split()


def _get_layer_list(md, key, ni, shape):
    if key not in md:
        raise ValueError(f"missing media field: {key}")
    vals = md[key]
    if isinstance(vals, np.ndarray) and vals.ndim == 2 and ni == 1:
        vals = [vals]
    if len(vals) != ni:
        raise ValueError(f"{key}: expected {ni} layers, got {len(vals)}")
    out = []
    for a in vals:
        arr = np.asarray(a, dtype=float)
        if arr.shape != shape:
            raise ValueError(
                f"{key}: array shape {arr.shape} != expected {shape}"
            )
        out.append(arr)
    return out


def write_md3lay(fname, md, verbose=False):
    media_type = str(md["media_type"])
    if media_type not in LAYER_PROPS:
        raise ValueError(f"unsupported media_type: {media_type}")
    props = LAYER_PROPS[media_type]
    ni = int(md["num_of_intfce"])
    nx = int(md["nx"])
    ny = int(md["ny"])
    shape = (nx, ny)
    elev = _get_layer_list(md, "elev", ni, shape)
    data = []
    for p in props:
        base = _get_layer_list(md, p, ni, shape)
        coef = _get_layer_list(md, p + "_coef", ni, shape)
        pow_ = _get_layer_list(md, p + "_pow", ni, shape)
        data.append((base, coef, pow_))

    with open(fname, "w") as fid:
        fid.write(media_type + "\n")
        fid.write(f"{ni}\n")
        fid.write(
            f"{nx} {ny} {_g(md['x0'])} {_g(md['y0'])} "
            f"{_g(md['dx'])} {_g(md['dy'])}\n"
        )
        for ilay in range(ni):
            if verbose:
                print(f"{ilay + 1}th-layer of total {ni} layers")
            for j in range(ny):
                for i in range(nx):
                    vals = [_g(elev[ilay][i, j])]
                    for base, coef, pow_ in data:
                        vals.extend([
                            _g(base[ilay][i, j]),
                            _g(coef[ilay][i, j]),
                            _g(pow_[ilay][i, j]),
                        ])
                    fid.write(" ".join(vals) + "\n")
    return fname


def read_md3lay(fname):
    tok = _read_tokens(fname)
    p = 0
    media_type = tok[p]
    p += 1
    if media_type not in LAYER_PROPS:
        raise ValueError(f"unsupported media_type: {media_type}")
    props = LAYER_PROPS[media_type]
    ni = int(tok[p]); p += 1
    nx = int(tok[p]); ny = int(tok[p + 1]); p += 2
    x0, y0, dx, dy = (float(tok[p + k]) for k in range(4)); p += 4
    ncols = 1 + 3 * len(props)
    need = ni * ny * nx * ncols
    if len(tok) - p < need:
        raise ValueError(f"{fname}: insufficient data")
    vals = np.array([float(v) for v in tok[p:p + need]], dtype=float)
    arr = vals.reshape(ni, ny, nx, ncols)
    md = {
        "media_type": media_type,
        "num_of_intfce": ni,
        "nx": nx,
        "ny": ny,
        "x0": x0,
        "y0": y0,
        "dx": dx,
        "dy": dy,
    }
    md["elev"] = [arr[l, :, :, 0].T.copy() for l in range(ni)]
    for idx, prop in enumerate(props):
        base = 1 + 3 * idx
        md[prop] = [arr[l, :, :, base].T.copy() for l in range(ni)]
        md[prop + "_coef"] = [
            arr[l, :, :, base + 1].T.copy() for l in range(ni)
        ]
        md[prop + "_pow"] = [
            arr[l, :, :, base + 2].T.copy() for l in range(ni)
        ]
    return md


def write_md3grd(fname, md, verbose=False):
    media_type = str(md["media_type"])
    if media_type not in GRID_PROPS:
        raise ValueError(f"unsupported media_type: {media_type}")
    props = GRID_PROPS[media_type]
    nl = int(md["num_of_intfce"])
    nx = int(md["nx"])
    ny = int(md["ny"])
    npoints = [int(v) for v in md["num_of_point_per_lay"]]
    if len(npoints) != nl:
        raise ValueError("num_of_point_per_lay length must equal num_of_intfce")

    def get_layers(key):
        if key not in md:
            raise ValueError(f"missing media field: {key}")
        vals = md[key]
        if len(vals) != nl:
            raise ValueError(f"{key}: expected {nl} layers, got {len(vals)}")
        out = []
        for ilay in range(nl):
            shape = (nx, ny, npoints[ilay])
            arr = np.asarray(vals[ilay], dtype=float)
            if arr.shape != shape:
                raise ValueError(
                    f"{key}[{ilay}] shape {arr.shape} != expected {shape}"
                )
            out.append(arr)
        return out

    elev = get_layers("elev")
    all_props = {p: get_layers(p) for p in props}
    data = [[all_props[p][ilay] for p in props] for ilay in range(nl)]
    with open(fname, "w") as fid:
        fid.write(media_type + "\n")
        fid.write(f"{nl}\n")
        fid.write("".join(f" {n}" for n in npoints) + "\n")
        fid.write(
            f"{nx} {ny} {_g(md['x0'])} {_g(md['y0'])} "
            f"{_g(md['dx'])} {_g(md['dy'])}\n"
        )
        for ilay in range(nl):
            if verbose:
                print(f"{ilay + 1}th-layer of total {nl} layers")
            for k in range(npoints[ilay]):
                for j in range(ny):
                    for i in range(nx):
                        vals = [_g(elev[ilay][i, j, k])]
                        vals.extend(
                            _g(data[ilay][pidx][i, j, k])
                            for pidx in range(len(props))
                        )
                        fid.write(" ".join(vals) + "\n")
    return fname


def read_md3grd(fname):
    tok = _read_tokens(fname)
    p = 0
    media_type = tok[p]; p += 1
    if media_type not in GRID_PROPS:
        raise ValueError(f"unsupported media_type: {media_type}")
    props = GRID_PROPS[media_type]
    nl = int(tok[p]); p += 1
    npoints = [int(tok[p + k]) for k in range(nl)]; p += nl
    nx = int(tok[p]); ny = int(tok[p + 1]); p += 2
    x0, y0, dx, dy = (float(tok[p + k]) for k in range(4)); p += 4
    total = int(sum(npoints))
    ncols = 1 + len(props)
    need = total * ny * nx * ncols
    if len(tok) - p < need:
        raise ValueError(f"{fname}: insufficient data")
    vals = np.array([float(v) for v in tok[p:p + need]], dtype=float)
    arr = vals.reshape(total, ny, nx, ncols)
    md = {
        "media_type": media_type,
        "num_of_intfce": nl,
        "num_of_point_per_lay": npoints,
        "nx": nx,
        "ny": ny,
        "x0": x0,
        "y0": y0,
        "dx": dx,
        "dy": dy,
        "elev": [],
    }
    for prop in props:
        md[prop] = []
    start = 0
    for ilay in range(nl):
        stop = start + npoints[ilay]
        block = arr[start:stop]
        # block shape (k_lay, ny, nx, ncols) -> (nx, ny, k_lay)
        md["elev"].append(block[:, :, :, 0].transpose(2, 1, 0).copy())
        for idx, prop in enumerate(props):
            md[prop].append(
                block[:, :, :, 1 + idx].transpose(2, 1, 0).copy()
            )
        start = stop
    return md
