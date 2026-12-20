"""Port of md3lay_import.m: read a legacy 3-D layer-media file."""
from __future__ import annotations

import sys
from pathlib import Path

project_root = Path(__file__).resolve().parents[1]
if str(project_root) not in sys.path:
    sys.path.insert(0, str(project_root))

from prep_medium.media_io3d import read_md3lay


def md3lay_import(fnm_in):
    return read_md3lay(fnm_in)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: python md3lay_import.py <input.md3lay>")
    md = md3lay_import(sys.argv[1])
    print(md["media_type"], md["num_of_intfce"], md["nx"], md["ny"])
