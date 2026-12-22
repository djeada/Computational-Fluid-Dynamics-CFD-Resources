"""The Froude-number scripts and every number quoted in the note on dimensions."""

import importlib.util
import unittest
from math import log10, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1] / "scripts/plots"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / name / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


numbers = load("froude_number")
ship = load("ship_hull_in_water")


class ScriptTests(unittest.TestCase):
    def test_drag_law(self):
        # Stokes drag 3 pi mu D V at a small Reynolds number, no jump at Re = 1000.
        drag = numbers.sphere_drag(1e-6, 1e-4, 998.0, 1e-3)
        self.assertAlmostEqual(drag / (3 * pi * 1e-3 * 1e-4 * 1e-6), 1, places=2)
        below, above = numbers.sphere_drag_coefficient([999.9, 1000.1])
        self.assertAlmostEqual(below / above, 1, delta=0.01)

    def test_waves_travel_with_the_ship(self):
        for wavelength in ship.WAVE_LENGTHS:
            speed = ship.ship_speed_from_wavelength(wavelength)
            fr = ship.froude_number(speed, ship.HULL_LENGTH)
            self.assertAlmostEqual(
                wavelength / ship.HULL_LENGTH, 2 * pi * fr**2, places=12
            )


class NoteNumberTests(unittest.TestCase):
    def test_explosion(self):
        # Exponents of M, L, T for E, rho, t must combine to a length.
        table = np.array([[1, 1, 0], [2, -3, 0], [-2, 0, 1]])
        np.testing.assert_allclose(
            np.linalg.solve(table, [0, 1, 0]), [0.2, -0.2, 0.4], atol=1e-12
        )
        energy = 1.2 * 140**5 / 0.025**2
        self.assertAlmostEqual(energy / 1e14, 1.0, places=1)
        self.assertAlmostEqual(energy / 4.184e12, 25, delta=0.5)

    def test_sphere_groups(self):
        # Columns rho, V, D; solve for the exponents that cancel F and mu.
        table = np.array([[1, 0, 0], [-3, 1, 1], [0, -1, 0]])
        np.testing.assert_allclose(np.linalg.solve(table, [-1, -1, 2]), [-1, -2, -2])
        np.testing.assert_allclose(np.linalg.solve(table, [-1, 1, 1]), [-1, -1, -1])
        speeds = np.array([0.01, 1.0, 10.0])
        drags = [numbers.sphere_drag(speeds, *s[1:]) for s in numbers.SPHERES]
        spread = np.max(drags, axis=0) / np.min(drags, axis=0)
        self.assertAlmostEqual(log10(spread.max()), 7, delta=0.1)

    def test_sizes_at_which_forces_balance(self):
        for key, size in (
            ("Re", 1e-6),
            ("We", 0.073e-3),
            ("Fr2", 0.102),
            ("Bo", 2.73e-3),
        ):
            self.assertAlmostEqual(numbers.force_ratios(size)[key], 1, delta=0.02)

    def test_ships(self):
        hull = numbers.FR_HULL_SPEED
        self.assertAlmostEqual(hull, 0.40, places=2)
        self.assertAlmostEqual(hull * sqrt(9.81 * 10), 4.0, places=1)
        self.assertAlmostEqual(hull * sqrt(9.81 * 20), 5.6, places=1)
        self.assertAlmostEqual(
            ship.froude_number(ship.ship_speed_from_wavelength(4.0), 10), 0.25, places=2
        )
        model = 10 * sqrt(4 / 100)
        self.assertAlmostEqual(model, 2)
        self.assertAlmostEqual(numbers.froude_number(10, 9.81, 100), 0.32, places=2)
        self.assertAlmostEqual(20 * 5**2 * 25**2 / 1e3, 313, delta=0.6)
        self.assertAlmostEqual((10 * 100) / (model * 4), 125)
        self.assertAlmostEqual(125 * model, 250)

    def test_exercises(self):
        self.assertAlmostEqual(0.2 * 10 / 0.05, 40)
        self.assertAlmostEqual(10 * 0.05 / 1.5e-5 / 1e4, 3.3, places=1)
        self.assertAlmostEqual(200 / 343, 0.58, places=2)
        self.assertAlmostEqual(20 / 343, 0.06, places=2)
        speed = 900 * 1e-3 / (998 * 0.01)
        self.assertAlmostEqual(speed, 0.090, places=3)
        ratio = 998 * speed**2 / 900
        self.assertAlmostEqual(ratio, 0.0090, places=4)
        self.assertAlmostEqual(1 / ratio, 111, delta=0.5)


if __name__ == "__main__":
    unittest.main()
