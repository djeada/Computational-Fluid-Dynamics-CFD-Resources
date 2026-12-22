"""The setup script and every number quoted in the note on turbulence modeling in CFD."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    path = SCRIPTS / name / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


t = load("algorithms/turbulence_model_setup")


class ScriptTests(unittest.TestCase):
    def test_law_of_the_wall_limits(self):
        self.assertAlmostEqual(t.spalding_u_plus(0.1)[0], 0.1, places=4)
        y = 1e4
        self.assertAlmostEqual(
            t.spalding_u_plus(y)[0], np.log(y) / 0.41 + 5, delta=0.01
        )

    def test_decay_solves_the_model(self):
        x, dx = 3.0, 1e-4
        k, w = t.freestream_decay(np.array([x - dx, x, x + dx]), 30, 0.135, 900)
        self.assertAlmostEqual(
            30 * (k[2] - k[0]) / (2 * dx) / (-0.09 * k[1] * w[1]), 1, places=5
        )
        self.assertAlmostEqual(
            30 * (w[2] - w[0]) / (2 * dx) / (-0.0828 * w[1] ** 2), 1, places=5
        )


class NoteNumberTests(unittest.TestCase):
    def test_wall_treatments(self):
        y = np.array([3, 5, 10, 30])
        lost = 1 - t.linear_stress_ratio(y)
        np.testing.assert_allclose(lost, [0.005, 0.03, 0.17, 0.58], atol=5e-3)
        y = np.linspace(5, 30, 300)
        best = np.maximum(t.linear_stress_ratio(y), t.log_law_stress_ratio(y))
        self.assertAlmostEqual(1 - best.min(), 0.25, places=2)
        self.assertGreater(t.log_law_stress_ratio(30)[0], 0.9)

    def test_van_floor(self):
        re = 30 * 4 / 1.5e-5
        self.assertAlmostEqual(re, 8e6)
        self.assertAlmostEqual(re**0.2, 24.0, delta=0.05)
        self.assertAlmostEqual(t.friction_coefficient(re), 0.0024, places=5)
        self.assertAlmostEqual(np.sqrt(0.0024 / 2), 0.0346, places=4)
        self.assertAlmostEqual(t.friction_velocity(), 1.04, places=2)
        self.assertAlmostEqual(1e3 * t.wall_distance(1), 0.0144, places=4)
        delta = t.boundary_layer_thickness(4, re)
        self.assertAlmostEqual(1e3 * delta, 62, delta=0.5)
        first = 2 * t.wall_distance(1)
        self.assertAlmostEqual(1e3 * first, 0.029, places=3)
        self.assertAlmostEqual(1e3 * 2 * t.wall_distance(50), 1.44, places=2)
        self.assertAlmostEqual(1 + 0.2 * delta / first, 427, delta=1)
        self.assertAlmostEqual(np.log(427) / np.log(1.2), 33.2, places=1)
        self.assertEqual(t.layers_to_cover(first, delta), 34)
        self.assertEqual(t.layers_to_cover(50 * first, delta), 13)
        self.assertAlmostEqual(delta / first, 2130, delta=5)
        self.assertEqual(t.layers_to_cover(first, delta, 1.1), 57)
        self.assertEqual(t.layers_to_cover(first, delta, 1.4), 21)
        self.assertAlmostEqual(1e3 * first * 1.4**20, 24, delta=0.3)

    def test_inlet(self):
        k0, omega0, nu_t = t.inlet_values(30, 0.01, 10)
        self.assertAlmostEqual(k0, 0.135)
        self.assertAlmostEqual(nu_t, 1.5e-4)
        self.assertAlmostEqual(omega0, 900)
        g = 1 + 0.0828 * 900 * 10 / 30
        self.assertAlmostEqual(g, 25.8, places=1)
        self.assertAlmostEqual(g ** (0.09 / 0.0828), 34.3, places=1)
        k, _ = t.freestream_decay(10, 30, k0, omega0)
        self.assertAlmostEqual(k, 0.0039, places=4)
        self.assertAlmostEqual(100 * np.sqrt(2 * k / 3) / 30, 0.17, places=2)

    def test_eddy_resolving_cost(self):
        unit = 0.0144e-3
        dx, dz = 60 * unit, 20 * unit
        self.assertAlmostEqual(1e3 * dx, 0.87, delta=0.007)
        self.assertAlmostEqual(1e3 * dz, 0.29, places=2)
        self.assertAlmostEqual(4 / dx * 1.8 / dz / 1e6, 29, delta=0.4)
        self.assertAlmostEqual(4 / 0.02 * 1.8 / 0.02, 18000)
        self.assertAlmostEqual(1e6 * dx / 30, 29, delta=0.3)
        self.assertAlmostEqual(10 * 4 / 30 / 29e-6, 46000, delta=100)

    def test_sources(self):
        self.assertAlmostEqual(0.09 * 900 * 0.031, 2.5, places=1)
        self.assertAlmostEqual(1 / 3.5, 0.29, places=2)

    def test_exercises(self):
        cf = t.friction_coefficient(5e7)
        self.assertAlmostEqual(cf, 0.00166, places=5)
        u_tau = 5 * np.sqrt(cf / 2)
        self.assertAlmostEqual(u_tau, 0.144, places=3)
        self.assertAlmostEqual(2e3 * 1e-6 / u_tau, 0.014, places=3)
        k = 1.5 * (0.005 * 30) ** 2
        self.assertAlmostEqual(k, 0.03375)
        self.assertAlmostEqual(k / 1.5e-4, 225)
        self.assertAlmostEqual(0.0828 * 225 / 3, 6.2, places=1)
        self.assertAlmostEqual(30 / 0.0828 / 10, 36, delta=0.3)
        self.assertAlmostEqual(k / (30 / 0.828) / 1.5e-5, 62, delta=0.2)
        self.assertAlmostEqual(30 / (0.0828 * 225), 1.6, places=1)
        low = t.log_law_stress_ratio(np.array([15, 7.5]))
        np.testing.assert_allclose(1 - low, [0.2, 0.45], atol=5e-3)
        explicit = 0.2 + 0.5 * (3 - 0.9)
        self.assertAlmostEqual(explicit, 1.25)
        self.assertAlmostEqual(1.7 / 3.25, 0.523, places=3)
        self.assertAlmostEqual(explicit + 0.5 * (3 - 4.5 * explicit), -0.06, places=2)


if __name__ == "__main__":
    unittest.main()
