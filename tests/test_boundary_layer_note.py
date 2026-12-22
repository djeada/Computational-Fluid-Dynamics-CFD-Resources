"""The Blasius/Falkner-Skan solver and every number quoted in the boundary-layer note."""

import importlib.util
import unittest
from math import log, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/algorithms/blasius_falkner_skan/main.py"
spec = importlib.util.spec_from_file_location("blasius_falkner_skan", PATH)
solver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(solver)

NU = 1.5e-5


def friction(re):
    return 0.0592 / re**0.2


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.shear, cls.sol = solver.solve()

    def test_blasius_constants(self):
        self.assertAlmostEqual(self.shear, 0.33206, places=5)
        expected = [4.910, 1.7208, 0.6641]
        np.testing.assert_allclose(
            solver.thicknesses(self.sol), expected, atol=5e-4, rtol=0
        )
        # Momentum balance: theta equals twice the wall shear.
        self.assertAlmostEqual(solver.thicknesses(self.sol)[2], 2 * self.shear, 5)

    def test_quoted_profile(self):
        quoted = [0, 0.330, 0.630, 0.846, 0.956, 0.992]
        u = self.sol.sol(np.arange(6))[1]
        np.testing.assert_allclose(u, quoted, atol=5.1e-4, rtol=0)

    def test_pressure_gradient(self):
        for m, shear in ((1 / 3, 0.757), (-0.06, 0.183), (solver.M_SEPARATION, 0.0)):
            self.assertAlmostEqual(solver.solve(m)[0], shear, delta=2e-3)


class NoteNumberTests(unittest.TestCase):
    def test_laminar_example(self):
        re = 10 * 0.5 / NU
        root = sqrt(re)
        self.assertAlmostEqual(root, 577, delta=0.5)
        for constant, millimetres in ((4.91, 4.25), (1.7208, 1.49), (0.6641, 0.575)):
            self.assertAlmostEqual(500 * constant / root, millimetres, delta=5e-3)
        self.assertAlmostEqual(60 * 0.664 / root, 0.069, places=3)
        self.assertAlmostEqual(60 * 0.5 * 1.328 / root, 0.069, places=3)
        self.assertAlmostEqual(1.7208 / 0.6641, 2.59, places=2)

    def test_turbulent_example(self):
        re = 10 * 0.5 / NU
        self.assertAlmostEqual(500 * 0.37 / re**0.2, 14.5, delta=0.05)
        self.assertAlmostEqual(friction(re), 4.7e-3, delta=5e-5)
        self.assertAlmostEqual(friction(5e5) / (0.664 / sqrt(5e5)), 4.6, delta=0.05)

    def test_first_cell(self):
        for speed, x, height in ((30, 1, 12e-6), (70, 0.5, 5.4e-6)):
            u_tau = speed * sqrt(friction(speed * x / NU) / 2)
            self.assertAlmostEqual(NU / u_tau, height, delta=5e-7)
        thickness = 0.37 / 2e6**0.2
        self.assertAlmostEqual(thickness, 0.020, places=3)
        self.assertAlmostEqual(log(1 + 0.02 * 0.2 / 12e-6) / log(1.2), 32, delta=0.5)

    def test_momentum_integral(self):
        self.assertAlmostEqual(4 / sqrt(30), 0.730, places=3)
        self.assertAlmostEqual(2 / sqrt(12), 0.577, places=3)
        self.assertAlmostEqual(1 - 0.577 / 0.664, 0.13, places=2)


if __name__ == "__main__":
    unittest.main()
