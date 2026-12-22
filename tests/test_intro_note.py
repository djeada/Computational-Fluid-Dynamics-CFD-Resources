"""Every number quoted in the introduction to fluid mechanics, and its script."""

import importlib.util
import unittest
from math import sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/plots/microscopic_view/main.py"
spec = importlib.util.spec_from_file_location("microscopic_view", PATH)
view = importlib.util.module_from_spec(spec)
spec.loader.exec_module(view)


class ScriptTests(unittest.TestCase):
    def test_counted_density_has_the_expected_mean_and_scatter(self):
        rng = np.random.default_rng(1)
        for side in (2e-8, 2e-7):  # below and above the switch to a normal law
            box = np.full(4000, side)
            relative = view.measured_density(box, rng) / view.box_average(side)
            spread = 1 / sqrt(view.number_density() * side**3)
            self.assertAlmostEqual(relative.mean(), 1, delta=4 * spread / sqrt(4000))
            self.assertAlmostEqual(relative.std() / spread, 1, delta=0.05)

    def test_box_average_is_the_integral_of_the_density(self):
        for side in (1e-6, 1e-3, 7e-3):
            x = (np.arange(20000) + 0.5) / 20000 * side
            density = 1 + view.FLOW_AMPLITUDE * np.sin(x / view.FLOW_LENGTH)
            self.assertAlmostEqual(density.mean(), view.box_average(side), places=7)

    def test_field_is_divergence_free(self):
        step, x, y = 1e-5, 1.3, 2.1
        du = view.velocity(x + step, y)[0] - view.velocity(x - step, y)[0]
        dv = view.velocity(x, y + step)[1] - view.velocity(x, y - step)[1]
        self.assertAlmostEqual(du + dv, 0, places=12)


class NoteNumberTests(unittest.TestCase):
    def test_molecules_in_a_box(self):
        n = view.number_density()
        self.assertAlmostEqual(n / 1e25, 2.50, places=2)
        self.assertAlmostEqual(n * 1e-6 / 1e19, 2.5, places=1)
        for side, count, scatter in (
            (1e-8, 25, 0.20),
            (1e-7, 2.5e4, 0.006),
            (1e-6, 2.5e7, 0.0002),
        ):
            self.assertAlmostEqual(n * side**3 / count, 1, delta=0.01)
            self.assertAlmostEqual(1 / sqrt(n * side**3) / scatter, 1, delta=0.06)
        self.assertAlmostEqual((1e4 / n) ** (1 / 3) * 1e9, 74, delta=0.5)
        spacing = n ** (-1 / 3) / view.MOLECULE_DIAMETER
        self.assertAlmostEqual(spacing, 10, delta=1)

    def test_knudsen_numbers(self):
        free = view.mean_free_path()
        self.assertAlmostEqual(free * 1e9, 66, delta=0.5)
        self.assertAlmostEqual(free / 4, 1.6e-8, delta=5e-10)
        self.assertAlmostEqual(free / 1e-6, 0.066, places=3)
        self.assertAlmostEqual(view.mean_free_path(0.032, 195), 0.14, places=2)
        self.assertAlmostEqual(view.mean_free_path(0.032, 195) / 5, 0.03, delta=0.003)
        self.assertAlmostEqual(view.mean_free_path(1.0) * 1e3, 6.7, delta=0.05)

    def test_wind_and_cyclist(self):
        acceleration = 500 / 5e5 / 1.2
        self.assertAlmostEqual(acceleration, 8.3e-4, delta=5e-6)
        self.assertAlmostEqual(3600 * acceleration, 3.0, places=1)
        self.assertAlmostEqual(500 / 101325, 0.005, places=3)
        self.assertAlmostEqual(10 / 343, 0.03, places=2)
        self.assertAlmostEqual(10 * 0.5 / 1.5e-5, 3.3e5, delta=5e3)
        self.assertAlmostEqual(2 * 0.015 / 1e-6, 3e4, delta=1)


if __name__ == "__main__":
    unittest.main()
