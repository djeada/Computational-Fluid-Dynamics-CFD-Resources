"""Every number quoted in the note on the strategy of CFD."""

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


duct = load("plots/comparing_grid_convergence")

HEAT_CAPACITY_FLOW = 0.05 * 4180  # [W/K]
WALL = 200 * np.pi * 0.02  # heat transfer coefficient times perimeter [W/(m K)]


def march(n, length=1.0):
    dx = length / (n - 1)
    return (1 + dx) ** -np.arange(n)


def temperature(u):
    return 10 + 50 * np.asarray(u)


class PipeTests(unittest.TestCase):
    def test_length_and_exact_outlet(self):
        self.assertAlmostEqual(HEAT_CAPACITY_FLOW, 209)
        self.assertAlmostEqual(WALL, 12.57, places=2)
        self.assertAlmostEqual(HEAT_CAPACITY_FLOW / WALL, 16.6, places=1)
        self.assertAlmostEqual(temperature(np.exp(-1)), 28.39, places=2)

    def test_hand_solution_and_heat_balance(self):
        t = temperature(march(4))
        np.testing.assert_allclose(t, [60, 47.5, 38.125, 31.09375], rtol=1e-12)
        length = HEAT_CAPACITY_FLOW / WALL
        loss = WALL * length / 3 * (t[1:] - 10)
        np.testing.assert_allclose(loss, [2612.5, 1959.4, 1469.5], atol=0.05)
        self.assertAlmostEqual(loss.sum(), 6041.4, places=1)
        self.assertAlmostEqual(HEAT_CAPACITY_FLOW * (60 - t[-1]), loss.sum(), 8)
        exact = HEAT_CAPACITY_FLOW * 50 * (1 - np.exp(-1))
        self.assertAlmostEqual(exact, 6606, delta=0.5)
        np.testing.assert_allclose(
            length * np.arange(4) / 3, [0, 5.54, 11.09, 16.63], atol=5e-3
        )

    def test_refinement_table(self):
        n = np.array([4, 8, 16, 32])
        t = np.array([temperature(march(k)[-1]) for k in n])
        error = t - temperature(np.exp(-1))
        np.testing.assert_allclose(t, [31.09, 29.63, 28.99, 28.69], atol=6e-3)
        np.testing.assert_allclose(error, [2.70, 1.24, 0.60, 0.29], atol=6e-3)
        order = np.log(error[:-1] / error[1:]) / np.log((n[1:] - 1) / (n[:-1] - 1))
        np.testing.assert_allclose(order, [0.92, 0.96, 0.98], atol=6e-3)


class NoteNumberTests(unittest.TestCase):
    def test_blockage(self):
        blockage = 2.2 / 48
        self.assertAlmostEqual(blockage, 0.046, places=3)
        self.assertAlmostEqual(1 / (1 - blockage), 1.048, places=3)
        self.assertAlmostEqual(1 / (1 - blockage) ** 2, 1.10, places=2)

    def test_loose_tolerance(self):
        exact = duct.exact_flow_rate()

        def error(n, tolerance):
            w = duct.solve_duct_iteratively(n, tolerance)[0]
            return 100 * (duct.flow_rate(w) / exact - 1)

        self.assertAlmostEqual(error(128, 1e-3), -55, delta=0.5)
        self.assertAlmostEqual(error(128, 1e-5), -1.41, places=2)
        grid = 100 * (duct.flow_rate(duct.solve_duct(128)) / exact - 1)
        self.assertAlmostEqual(grid, -0.02, places=3)
        self.assertAlmostEqual(error(128, 1e-5) / grid, 70, delta=3)
        values = [error(n, 1e-4) for n in (16, 32, 64)]
        np.testing.assert_allclose(values, [-1.46, -1.18, -3.45], atol=6e-3)
        self.assertAlmostEqual(2.27 / 0.28, 8, delta=0.2)

    def test_exercises(self):
        t = temperature(march(5))
        np.testing.assert_allclose(t, [60, 50, 42, 35.6, 30.48], atol=1e-9)
        self.assertAlmostEqual(t[-1] - 28.394, 2.09, places=2)
        f = [march(n)[-1] for n in (5, 9, 17)]
        np.testing.assert_allclose(f, [0.4096, 0.389744, 0.379085], atol=6e-7)
        ratio = (f[0] - f[1]) / (f[1] - f[2])
        self.assertAlmostEqual(ratio, 1.863, places=3)
        p = np.log2(ratio)
        self.assertAlmostEqual(p, 0.90, places=2)
        limit = f[2] - (f[1] - f[2]) / (2**p - 1)
        self.assertAlmostEqual(limit, 0.3667, places=4)
        exact = temperature(np.exp(-1))
        self.assertAlmostEqual(temperature(limit), 28.34, places=2)
        self.assertAlmostEqual(exact - temperature(limit), 0.06, places=2)
        self.assertAlmostEqual(temperature(f[2]) - exact, 0.56, places=2)
        np.testing.assert_allclose(
            (2 / 3) ** np.arange(4), [1, 0.667, 0.444, 0.296], atol=5e-4
        )
        self.assertEqual(temperature(-2), -90)
        self.assertEqual(temperature(4), 210)
        self.assertEqual(5e6 * 12 + 4e6, 64e6)
        self.assertAlmostEqual(8e12 / 64e6, 125000)


if __name__ == "__main__":
    unittest.main()
