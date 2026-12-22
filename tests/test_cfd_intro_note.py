"""The square-duct solver and every number quoted in the CFD introduction note."""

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


class SolverTests(unittest.TestCase):
    def test_discrete_equation_is_satisfied(self):
        n = 8
        w = duct.solve_duct(n)
        neighbours = w[2:, 1:-1] + w[:-2, 1:-1] + w[1:-1, 2:] + w[1:-1, :-2]
        residual = 4 * w[1:-1, 1:-1] - neighbours - 1 / n**2
        self.assertLess(np.max(np.abs(residual)), 1e-14)

    def test_second_order(self):
        exact = duct.exact_flow_rate()
        errors = [duct.flow_rate(duct.solve_duct(n)) - exact for n in (32, 64)]
        self.assertAlmostEqual(np.log2(errors[0] / errors[1]), 2, delta=0.01)


class NoteNumberTests(unittest.TestCase):
    def test_hand_solutions(self):
        self.assertAlmostEqual(duct.solve_duct(2)[1, 1], 0.0625, places=12)
        w = duct.solve_duct(4)
        for value, factor in ((w[2, 2], 1.125), (w[1, 2], 0.875), (w[1, 1], 0.6875)):
            self.assertAlmostEqual(value, factor / 16, places=12)
        self.assertAlmostEqual(duct.flow_rate(w), 7.375 / 256, places=12)
        centre = duct.exact_velocity(0.5, 0.5)
        self.assertAlmostEqual(centre, 0.07367, places=5)
        self.assertAlmostEqual(1 - 0.0625 / centre, 0.15, delta=0.005)
        self.assertAlmostEqual(1 - w[2, 2] / centre, 0.046, places=3)
        self.assertAlmostEqual(1 - 0.0288 / duct.exact_flow_rate(), 0.18, places=2)

    def test_dimensional_duct(self):
        scale = 100 * 0.005**2 / 1e-3
        mean = scale * duct.exact_flow_rate()
        self.assertAlmostEqual(scale, 2.5)
        self.assertAlmostEqual(scale * duct.exact_velocity(0.5, 0.5), 0.184, places=3)
        self.assertAlmostEqual(mean, 0.088, places=3)
        self.assertAlmostEqual(1000 * mean * 0.005 / 1e-3, 440, delta=2)
        self.assertAlmostEqual(10 * mean, 0.88, places=2)

    def test_richardson(self):
        q8, q16 = (duct.flow_rate(duct.solve_duct(n)) for n in (8, 16))
        self.assertAlmostEqual(q8, 0.033423, places=6)
        self.assertAlmostEqual(q16, 0.034703, places=6)
        limit = q16 + (q16 - q8) / 3
        self.assertAlmostEqual(limit, 0.03513, places=5)
        exact = duct.exact_flow_rate()
        self.assertAlmostEqual(exact, 0.035144, places=6)
        self.assertLess(1 - limit / exact, 5e-4)
        self.assertAlmostEqual(100 * (1 - q16 / exact), 1.256, places=3)

    def test_costs(self):
        self.assertAlmostEqual(2 * 16**2 / 24, 21, delta=0.5)
        self.assertAlmostEqual(np.log10((1e4) ** 2.25), 9)

    def test_exercises(self):
        self.assertAlmostEqual(6.8e-8 / 4, 1.7e-8)
        self.assertAlmostEqual(6.8e-8 / 1e-5, 6.8e-3)
        n = 16 * np.sqrt(12.56)
        self.assertAlmostEqual(n, 56.7, places=1)
        self.assertAlmostEqual(56**2 / 15**2, 14, delta=0.1)
        q64 = duct.flow_rate(duct.solve_duct(64))
        self.assertAlmostEqual(100 * (1 - q64 / duct.exact_flow_rate()), 0.079, 3)
        self.assertAlmostEqual(20 * 8 * 6 / 0.01**3, 9.6e8, delta=1)
        self.assertAlmostEqual(20 * 8 * 6 / 0.02**3, 1.2e8, delta=1)


if __name__ == "__main__":
    unittest.main()
