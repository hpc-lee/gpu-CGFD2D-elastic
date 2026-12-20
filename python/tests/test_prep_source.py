import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from prep_source.stf_ricker import stf_ricker
from prep_source.stf_rickerderiv import stf_rickerderiv
from prep_source.stf_gauss import stf_gauss
from prep_source.stf_gaussderiv import stf_gaussderiv
from prep_source.src_export import src_export
from prep_source.gen_src_stfname import build_src as build_name_src
from prep_source.gen_src_stfvalue import build_src as build_value_src


class TestPrepSource(unittest.TestCase):
    def test_stf_functions(self):
        t = np.linspace(0.0, 1.0, 11)
        r = stf_ricker(t, 5.0, 0.5)
        rd = stf_rickerderiv(t, 5.0, 0.5)
        g = stf_gauss(t, 0.1, 0.2)
        gd = stf_gaussderiv(t, 0.1, 0.2)
        self.assertEqual(r.shape, t.shape)
        self.assertEqual(rd.shape, t.shape)
        self.assertEqual(g.shape, t.shape)
        self.assertEqual(gd.shape, t.shape)
        # gaussian is truncated to 0 <= t <= 2*t0
        self.assertEqual(float(g[-1]), 0.0)
        self.assertEqual(float(gd[-1]), 0.0)
        self.assertGreater(float(np.max(np.abs(g))), 0.0)

    def test_src_export_analytic_3d(self):
        src = build_name_src()
        with tempfile.TemporaryDirectory() as td:
            fn = os.path.join(td, "event.src")
            src_export(fn, src)
            lines = [ln for ln in open(fn).read().splitlines() if ln.strip()]
        self.assertEqual(lines[0], "event_3force_ricker")
        self.assertEqual(lines[1], "3")
        self.assertTrue(lines[2].startswith("0 4"))
        self.assertEqual(lines[3], "1 0")
        self.assertEqual(lines[4], "1 0")
        # 3 locations followed by 3 pairs of wavelet and force lines
        self.assertEqual(len(lines), 5 + 3 + 3 * 2)
        loc = lines[5].split()
        self.assertEqual(len(loc), 3)
        self.assertEqual(float(loc[0]), 1000.0)
        wav = lines[8].split()
        self.assertEqual(wav[1], "ricker")
        self.assertEqual(len(wav), 12)
        force = lines[9].split()
        self.assertEqual(len(force), 3)

    def test_src_export_discrete_moment_3d(self):
        src = build_value_src()
        with tempfile.TemporaryDirectory() as td:
            fn = os.path.join(td, "event.src")
            src_export(fn, src)
            lines = [ln for ln in open(fn).read().splitlines() if ln.strip()]
        self.assertEqual(lines[0], "event_3moment_discrete")
        self.assertEqual(lines[2].split(), ["1", "0.02", "51"])
        self.assertEqual(lines[3], "2 0")
        # 3 locations; per source: tstart + 51 moment lines
        self.assertEqual(len(lines), 5 + 3 + 3 * (1 + 51))
        first_moment = lines[9].split()
        self.assertEqual(len(first_moment), 6)

    def test_src_export_2d_layout(self):
        src = {
            "evtnm": "ev2d", "number_of_source": 1,
            "stf_is_discrete": 0, "stf_time_length": 1.0,
            "cmp_fi_mij": 3, "mechansim_type": 0,
            "loc_coord_type": 1, "loc_3dim": 0, "dim": 2,
            "x_coord": [10.0], "z_coord": [-20.0],
            "t_start": [0.0], "stf_name": ["ricker"],
            "stf_coefs": np.zeros((10, 1)),
            "Fx": [[1.0]], "Fz": [[2.0]],
            "Mxx": [[3.0]], "Mzz": [[4.0]], "Mxz": [[5.0]],
        }
        with tempfile.TemporaryDirectory() as td:
            fn = os.path.join(td, "ev2d.src")
            src_export(fn, src)
            lines = [ln for ln in open(fn).read().splitlines() if ln.strip()]
        self.assertEqual(lines[5].split(), ["10", "-20"])
        self.assertEqual(lines[7].split(), ["1", "2", "3", "4", "5"])


if __name__ == "__main__":
    unittest.main()
