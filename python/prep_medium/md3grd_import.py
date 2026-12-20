"""Port of md3grd_import.m: read a legacy 3-D grid-media file."""
from __future__ import annotations

import sys
from pathlib import Path

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_medium.media_io3d import read_md3grd


def md3grd_import(fnm_in):
    return read_md3grd(fnm_in)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: python md3grd_import.py <input.md3grd>")
    md = md3grd_import(sys.argv[1])
    print(md["media_type"], md["num_of_intfce"])
