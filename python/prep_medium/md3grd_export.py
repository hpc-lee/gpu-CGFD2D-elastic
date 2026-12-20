"""Port of md3grd_export.m: write a legacy 3-D grid-media file."""
from __future__ import annotations

import sys
from pathlib import Path

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_medium.media_io3d import write_md3grd


def md3grd_export(fnm_ou, md, verbose=False):
    return write_md3grd(fnm_ou, md, verbose=verbose)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(
            "usage: python md3grd_export.py <input.npz> <output.md3grd>"
        )
    import numpy as np
    d = np.load(sys.argv[1], allow_pickle=True)
    md = d["md"].item()
    print(md3grd_export(sys.argv[2], md, verbose=True))
