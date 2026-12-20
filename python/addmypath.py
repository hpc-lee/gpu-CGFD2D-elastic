"""Port of mfiles/addmypath.m: add the Python utility modules to sys.path."""
from __future__ import annotations

import sys
from pathlib import Path

PYTHON_ROOT = Path(__file__).resolve().parent


def addmypath():
    root = str(PYTHON_ROOT)
    if root not in sys.path:
        sys.path.insert(0, root)
    return sys.path


if __name__ == "__main__":
    addmypath()
    print(PYTHON_ROOT)
