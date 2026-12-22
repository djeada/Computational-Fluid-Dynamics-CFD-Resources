"""The heating formulas and every number quoted in the energy note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "energy_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


heat = load("plots/viscous_heating_and_stagnation_temperature")


class ScriptTests(unittest.TestCase):
    def test_oil_film_balances(self):
        gap = heat.GAP
        y = np.linspace(0, gap, 1001)
        t = heat.heating(y)
        self.assertEqual((t[0], t[-1]), (0, 0))
        curvature = np.diff(t, 2) / (y[1] - y[0]) ** 2
        np.testing.assert_allclose(
            heat.K_OIL * curvature, -heat.dissipation(), rtol=1e-3
        )

    def test_convection_conduction(self):
        s = np.linspace(0, 1, 2001)
        for peclet in (2, 10, 50):
            t = heat.convection_conduction(s, peclet)
            self.assertAlmostEqual(t[0], 0)
            self.assertAlmostEqual(t[-1], 1)
            step = s[1] - s[0]
            slope = (t[2:] - t[:-2]) / (2 * step)
            curvature = np.diff(t, 2) / step**2
            np.testing.assert_allclose(curvature, peclet * slope, rtol=1e-3, atol=1e-7)
        self.assertTrue(np.isfinite(heat.convection_conduction(s, 1e4)).all())


class NoteNumberTests(unittest.TestCase):
    def test_oil_film(self):
        self.assertAlmostEqual(heat.dissipation() / 1e6, 4.64, places=2)
        self.assertAlmostEqual(float(heat.heating(heat.GAP / 2)), 1.0, places=6)
        self.assertAlmostEqual(heat.dissipation() * heat.GAP, 2320)
        self.assertAlmostEqual(0.29 * 4000, 1160)
        near = 1 - 1e-6
        slope = (1 - heat.couette_temperature(near, 2)) / 1e-6
        self.assertAlmostEqual(slope, 0, places=5)
        self.assertAlmostEqual(2 * np.sqrt(20), 8.9, delta=0.05)

    def test_stagnation(self):
        rise = heat.stagnation_rise
        self.assertAlmostEqual(rise(250, 1005), 31.1, places=1)
        self.assertAlmostEqual(rise(30, 1005), 0.45, places=2)
        self.assertAlmostEqual(rise(600, 1005), 179, delta=0.5)
        self.assertAlmostEqual(9.81 * 100 / 4182, 0.23, places=2)
        self.assertAlmostEqual(np.sqrt(0.7), 0.84, places=2)
        self.assertAlmostEqual(250 + 0.84 * rise(250, 1005), 276.1, places=1)

    def test_groups_and_exercises(self):
        self.assertAlmostEqual(1e-6 / 1.43e-7, 7, delta=0.05)
        self.assertAlmostEqual(1e5 / (4182 * 10), 2.4, delta=0.05)
        self.assertAlmostEqual(37000 / 998, 37.1, places=1)
        self.assertAlmostEqual(37000 / 998 / 4182, 0.0089, places=4)
        self.assertAlmostEqual(998 * 4182 / 1e6, 4.2, places=1)
        self.assertAlmostEqual(1e-6 / 2.86e-7, 3.50, places=2)
        self.assertAlmostEqual(30 + 0.286 * -20, 24.3, places=1)


if __name__ == "__main__":
    unittest.main()
