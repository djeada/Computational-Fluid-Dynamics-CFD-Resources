"""The sphere correlation and every number quoted in the drag note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "drag_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


from math import pi, sqrt  # noqa: E402

drag = load("plots/sphere_drag_and_streamlining")
counts = load("plots/drag_coefficient_prediction")
G = 9.81


class ScriptTests(unittest.TestCase):
    def test_sphere_limits(self):
        self.assertAlmostEqual(drag.sphere_drag_coefficient(1e-4) / 24e4, 1, places=3)
        # Within 10% of the Schiller-Naumann correlation, below Re = 800.
        for re in (1, 10, 100, 700):
            other = 24 / re * (1 + 0.15 * re**0.687)
            self.assertAlmostEqual(
                drag.sphere_drag_coefficient(re) / other, 1, delta=0.11
            )

    def test_terminal_velocity_balances_weight(self):
        d = 1e-3
        v = drag.terminal_velocity(d)
        cd = drag.sphere_drag_coefficient(1.2 * v * d / 1.81e-5)
        force = cd * 0.6 * v**2 * pi * d**2 / 4
        self.assertAlmostEqual(force / (996.8 * G * pi * d**3 / 6), 1, places=8)

    def test_surrogate_readme(self):
        cd, a, b = counts.generate_data()
        error_a, error_b = (a - cd) / counts.COUNT, (b - cd) / counts.COUNT
        self.assertEqual(int((abs(error_a) <= 5).sum()), 54)
        self.assertAlmostEqual(error_b.max(), 23, delta=0.5)
        self.assertAlmostEqual(error_b.min(), -17, delta=0.5)


class NoteNumberTests(unittest.TestCase):
    def test_car(self):
        force = [0.5 * 1.225 * v**2 * 0.66 for v in (30, 40)]
        self.assertAlmostEqual(force[0], 364, delta=0.5)
        self.assertAlmostEqual(force[1], 647, delta=0.5)
        self.assertAlmostEqual(force[0] * 0.03, 10.9, places=1)
        self.assertAlmostEqual(force[1] * 0.04, 25.9, places=1)
        self.assertAlmostEqual(force[0] / G, 37, delta=0.2)
        self.assertAlmostEqual((4 / 3) ** 3, 2.4, delta=0.05)
        self.assertAlmostEqual((4 / 3) ** 2 - 1, 0.78, places=2)

    def test_ball(self):
        area = pi * 0.05**2
        cd_air, cd_water = (float(drag.sphere_drag_coefficient(r)) for r in (1e5, 5e5))
        self.assertAlmostEqual(cd_air, 0.425, places=3)
        self.assertAlmostEqual(cd_water, 0.088, places=3)
        self.assertAlmostEqual(cd_air * 0.6125 * 225 * area, 0.46, places=2)
        self.assertAlmostEqual(cd_air * 499 * 25 * area, 42, delta=0.5)
        self.assertAlmostEqual(cd_water * 499 * 25 * area, 8.6, places=1)
        self.assertAlmostEqual(70 * 0.043 / 1.5e-5, 2e5, delta=2e3)

    def test_drops(self):
        self.assertAlmostEqual(drag.stokes_velocity(5e-5), 0.075, places=3)
        self.assertAlmostEqual(1.2 * 0.075 * 5e-5 / 1.81e-5, 0.25, places=2)
        self.assertAlmostEqual(drag.stokes_velocity(1e-3), 30, delta=0.1)
        self.assertAlmostEqual(drag.terminal_velocity(1e-3), 4.0, delta=0.05)

    def test_streamlining(self):
        best = (1 / 180) ** 0.25
        self.assertAlmostEqual(best, 0.27, places=2)
        t = np.linspace(0.1, 0.5, 4001)
        total = sum(drag.section_drag(t))
        self.assertAlmostEqual(t[np.argmin(total)], best, places=3)
        self.assertAlmostEqual(total.min(), 0.055, places=3)
        self.assertGreater(1.2 / total.min(), 20)

    def test_exercises(self):
        weight = 80 * G
        self.assertAlmostEqual(sqrt(2 * weight / 1.225 / 0.7), 42.8, places=1)
        v = sqrt(2 * weight / 1.225 / (1.3 * pi * 16))
        self.assertAlmostEqual(v, 4.43, places=2)
        self.assertAlmostEqual(v**2 / 2 / G, 1.0, places=2)
        self.assertAlmostEqual(0.32 * 0.6125 * 1000, 196)
        self.assertAlmostEqual(0.32 * 0.6125 * 225, 44.1, places=1)
        mu = 6590 * G * 4e-6 / (18 * 0.014)
        self.assertAlmostEqual(mu, 1.03, places=2)
        self.assertAlmostEqual(1260 * 0.014 * 0.002 / mu, 0.034, places=3)
        self.assertAlmostEqual(120 / 340, 0.35, places=2)


if __name__ == "__main__":
    unittest.main()
