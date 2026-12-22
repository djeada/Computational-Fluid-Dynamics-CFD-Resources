"""The Bernoulli examples and every number quoted in the note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "bernoulli_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


tubes = load("plots/bernoulli_venturi_siphon_pitot")
RHO, G = 998.0, 9.81


class ScriptTests(unittest.TestCase):
    def test_venturi_returns_the_pressure_it_was_given(self):
        v1 = tubes.venturi_speed()
        self.assertAlmostEqual(0.5 * RHO * ((4 * v1) ** 2 - v1**2), 20e3)

    def test_pitot_limits(self):
        self.assertAlmostEqual(tubes.pitot_reading(1e-3), 1, places=5)
        self.assertAlmostEqual(tubes.pitot_reading(0.2), 1 + 0.04 / 8, places=4)

    def test_siphon_path(self):
        s, _, z = tubes.siphon_path()
        self.assertAlmostEqual(z.max(), tubes.CREST, places=3)
        self.assertAlmostEqual(z[-1], -tubes.OUTLET)
        self.assertTrue((np.diff(s) >= 0).all())
        self.assertAlmostEqual(tubes.siphon_pressure(z[-1]), tubes.P_ATM)


class NoteNumberTests(unittest.TestCase):
    def test_pitot(self):
        v = np.sqrt(1000 / 1.225)
        self.assertAlmostEqual(v, 28.6, places=1)
        self.assertAlmostEqual(3.6 * v, 103, delta=0.5)
        for mach, percent in ((0.3, 1.1), (0.5, 3.2), (0.85, 9.3)):
            error = 100 * (tubes.pitot_reading(mach) - 1)
            self.assertAlmostEqual(error, percent, delta=0.05)

    def test_venturi(self):
        v1 = tubes.venturi_speed()
        self.assertAlmostEqual(v1, 1.63, delta=0.006)
        self.assertAlmostEqual(4 * v1, 6.54, places=2)
        self.assertAlmostEqual(np.pi / 4 * 0.01 * v1 * 1e3, 12.8, places=1)

    def test_tank_and_siphon(self):
        self.assertAlmostEqual(np.sqrt(2 * G * 2), 6.26, places=2)
        self.assertAlmostEqual(np.sqrt(2 * G * 3), 7.67, places=2)
        self.assertAlmostEqual(tubes.siphon_pressure(2.0) / 1e3, 52.4, places=1)
        self.assertAlmostEqual((101325 - 2340) / RHO / G, 10.1, places=1)
        self.assertAlmostEqual((101325 - 2340) / RHO / G - 3, 7.1, places=1)
        self.assertAlmostEqual(0.1 / 0.0186, 5, delta=0.5)

    def test_exercises(self):
        q = 0.5 * 1.225 * 2500
        self.assertAlmostEqual(q, 1531, delta=0.5)
        self.assertAlmostEqual((1 - 1.3**2) * q, -1057, delta=0.5)
        self.assertAlmostEqual(70000 * G / 122, 5630, delta=5)
        hole = 0.61 * np.pi * 0.01**2
        self.assertAlmostEqual(hole * np.sqrt(4 * G) * 1e3, 1.20, places=2)
        self.assertAlmostEqual(np.sqrt(4 / G) / hole, 3330, delta=5)
        v2 = np.sqrt(2 * (150000 - 2340) / RHO + 9)
        self.assertAlmostEqual(v2, 17.5, places=1)
        self.assertAlmostEqual(v2 / 3, 5.82, places=2)
        self.assertAlmostEqual(np.sqrt(3 / v2), 0.41, places=2)
        self.assertAlmostEqual(0.5 * 1.225 * 100, 61, delta=0.3)


if __name__ == "__main__":
    unittest.main()
