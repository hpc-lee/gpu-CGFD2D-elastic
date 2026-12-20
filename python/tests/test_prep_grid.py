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

from prep_grid.smooth2 import smooth2
from prep_grid.gdlay_export import gdlay_export
from prep_grid.gdlay_import import gdlay_import
from prep_grid.gen_single_lay import main as gen_single_main
from prep_grid.gen_multi_lay import main as gen_multi_main
from prep_grid.plot_gdlay import plot_gdlay, interpolate_grid


class TestPrepGrid(unittest.TestCase):
    def test_smooth2_constant_and_interior(self):
        a = np.ones((5, 7)) * 3.0
        b = smooth2(a, 1)
        np.testing.assert_allclose(b, a)
        a = np.arange(5 * 7, dtype=float).reshape(5, 7)
        b = smooth2(a, 1)
        # interior cell is average of 3x3 neighborhood
        expected = a[1:4, 1:6]
        ref = sum(
            a[1 + di:4 + di, 1 + dj:6 + dj]
            for di in (-1, 0, 1) for dj in (-1, 0, 1)
        ) / 9.0
        np.testing.assert_allclose(b[1:4, 1:6], ref)
        # ends use one-sided means
        self.assertAlmostEqual(b[0, 0], np.mean(a[0:2, 0:2]))

    def test_gdlay_roundtrip(self):
        ni, nx = 3, 5
        x = np.tile(np.arange(nx, dtype=float)[:, None], (1, ni))
        z = np.zeros((nx, ni))
        for n in range(ni):
            z[:, n] = n * 10.0 + np.sin(np.arange(nx))
        with tempfile.TemporaryDirectory() as td:
            fn = os.path.join(td, "test.gdlay")
            gdlay_export(fn, ni, nx, [4, 6], [1, 0], x, z)
            gd = gdlay_import(fn)
        self.assertEqual(gd["num_of_interfaces"], ni)
        self.assertEqual(gd["nx"], nx)
        np.testing.assert_array_equal(gd["num_of_cell_per_layer"], [4, 6])
        np.testing.assert_array_equal(gd["dz_is_equal_of_layer"], [1, 0])
        np.testing.assert_allclose(gd["x2d"], x, atol=0.01)
        np.testing.assert_allclose(gd["z2d"], z, atol=0.01)

    def test_gen_and_plot(self):
        with tempfile.TemporaryDirectory() as td:
            old = os.getcwd()
            try:
                os.chdir(td)
                fn1 = gen_single_main("single.gdlay")
                gd1 = gdlay_import(fn1)
                self.assertEqual(gd1["num_of_interfaces"], 2)
                self.assertEqual(gd1["nx"], 306)
                fn2 = gen_multi_main("multi.gdlay", seed=0)
                gd2 = gdlay_import(fn2)
                self.assertEqual(gd2["num_of_interfaces"], 4)
                self.assertEqual(list(gd2["num_of_cell_per_layer"]),
                                 [43, 10, 10])
                gx, gz = interpolate_grid(gd2)
                self.assertEqual(gx.shape[1], sum([43, 10, 10]) + 1)
                plot_gdlay(fn2, save_dir=td)
                self.assertTrue(os.path.exists(os.path.join(td,
                                                             "gdlay_grid.png")))
            finally:
                os.chdir(old)


if __name__ == "__main__":
    unittest.main()
