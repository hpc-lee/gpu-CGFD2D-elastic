import os
import sys
import tempfile
import unittest
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from prep_medium.media_io3d import (
    LAYER_PROPS, GRID_PROPS, write_md3lay, read_md3lay,
    write_md3grd, read_md3grd,
)
from prep_medium.md3lay_export import md3lay_export
from prep_medium.md3lay_import import md3lay_import
from prep_medium.md3grd_export import md3grd_export
from prep_medium.md3grd_import import md3grd_import
from prep_medium.plot_md3lay import plot_md3lay
from prep_medium.plot_md3grd import plot_md3grd
from prep_medium.show_md3lay import show_md3lay


class TestMedia3D(unittest.TestCase):
    def _make_md3lay(self, media_type, nx=3, ny=2, ni=2):
        rng = np.random.default_rng(1)
        md = {
            "media_type": media_type,
            "num_of_intfce": ni,
            "nx": nx, "ny": ny,
            "x0": -100.0, "y0": -200.0, "dx": 10.0, "dy": 20.0,
            "elev": [rng.normal(size=(nx, ny)) for _ in range(ni)],
        }
        for p in LAYER_PROPS[media_type]:
            md[p] = [rng.normal(size=(nx, ny)) for _ in range(ni)]
            md[p + "_coef"] = [rng.normal(size=(nx, ny)) for _ in range(ni)]
            md[p + "_pow"] = [rng.normal(size=(nx, ny)) for _ in range(ni)]
        return md

    def _make_md3grd(self, media_type, nx=3, ny=2, npoints=(2, 3)):
        rng = np.random.default_rng(2)
        ni = len(npoints)
        md = {
            "media_type": media_type,
            "num_of_intfce": ni,
            "num_of_point_per_lay": list(npoints),
            "nx": nx, "ny": ny,
            "x0": -100.0, "y0": -200.0, "dx": 10.0, "dy": 20.0,
            "elev": [rng.normal(size=(nx, ny, k)) for k in npoints],
        }
        for p in GRID_PROPS[media_type]:
            md[p] = [rng.normal(size=(nx, ny, k)) for k in npoints]
        return md

    def test_md3lay_all_media_types_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            for mt in LAYER_PROPS:
                md = self._make_md3lay(mt)
                fn = os.path.join(td, f"{mt}.md3lay")
                md3lay_export(fn, md)
                out = md3lay_import(fn)
                self.assertEqual(out["media_type"], mt)
                self.assertEqual(out["num_of_intfce"], md["num_of_intfce"])
                self.assertEqual(out["nx"], md["nx"])
                self.assertEqual(out["ny"], md["ny"])
                np.testing.assert_allclose(out["x0"], md["x0"])
                for key in ["elev"] + LAYER_PROPS[mt]:
                    for n in range(md["num_of_intfce"]):
                        np.testing.assert_allclose(
                            out[key][n], md[key][n], rtol=1e-8, atol=1e-8
                        )
                for p in LAYER_PROPS[mt]:
                    for suf in ("_coef", "_pow"):
                        for n in range(md["num_of_intfce"]):
                            np.testing.assert_allclose(
                                out[p + suf][n], md[p + suf][n],
                                rtol=1e-8, atol=1e-8,
                            )

    def test_md3grd_all_media_types_roundtrip(self):
        with tempfile.TemporaryDirectory() as td:
            for mt in GRID_PROPS:
                md = self._make_md3grd(mt)
                fn = os.path.join(td, f"{mt}.md3grd")
                md3grd_export(fn, md)
                out = md3grd_import(fn)
                self.assertEqual(out["media_type"], mt)
                self.assertEqual(out["num_of_intfce"], md["num_of_intfce"])
                self.assertEqual(out["num_of_point_per_lay"],
                                 md["num_of_point_per_lay"])
                for key in ["elev"] + GRID_PROPS[mt]:
                    for n in range(md["num_of_intfce"]):
                        np.testing.assert_allclose(
                            out[key][n], md[key][n], rtol=1e-8, atol=1e-8
                        )

    def test_plot_and_show_smoke(self):
        with tempfile.TemporaryDirectory() as td:
            md = self._make_md3lay("elastic_isotropic")
            fn = os.path.join(td, "m.md3lay")
            md3lay_export(fn, md)
            plot_md3lay(fn, save_dir=td)
            show_md3lay(fn, save_dir=td)
            self.assertTrue(os.path.exists(os.path.join(td,
                                                         "md3lay_elev.png")))
            self.assertTrue(os.path.exists(os.path.join(td,
                                                         "show_md3lay_vp.png")))
            gd = self._make_md3grd("elastic_isotropic")
            fg = os.path.join(td, "g.md3grd")
            md3grd_export(fg, gd)
            plot_md3grd(fg, save_dir=td)
            self.assertTrue(os.path.exists(os.path.join(td,
                                                         "md3grd_slice.png")))


if __name__ == "__main__":
    unittest.main()
