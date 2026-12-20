import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from prep_station.prep_station import prep_station


class TestPrepStation(unittest.TestCase):
    def test_prep_station(self):
        with tempfile.TemporaryDirectory() as td:
            fn = os.path.join(td, "station.list")
            prep_station(fn, nx=4, dh=100.0)
            lines = open(fn).read().splitlines()
        self.assertEqual(len(lines), 5)
        self.assertEqual(int(lines[0]), 4)
        parts = lines[1].split()
        self.assertEqual(parts[0], "recv1_x_z")
        self.assertEqual(parts[1:3], ["1", "1"])
        self.assertAlmostEqual(float(parts[3]), 0.0)
        self.assertAlmostEqual(float(parts[4]), 0.0)
        parts = lines[4].split()
        self.assertEqual(parts[0], "recv4_x_z")
        self.assertAlmostEqual(float(parts[3]), 300.0)


if __name__ == "__main__":
    unittest.main()
