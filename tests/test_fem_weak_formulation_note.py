"""Every number quoted in notes/numerical/fem/weak_formulation_pde.md."""

import importlib.util
import unittest
from math import pi
from pathlib import Path

import matplotlib
import numpy as np
from scipy.linalg import eigh

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1] / "scripts/algorithms/fem_1d_poisson/main.py"
spec = importlib.util.spec_from_file_location("fem_1d_poisson", PATH)
fem = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fem)


def dense(bands):
    return np.diag(bands[1]) + np.diag(bands[0, 1:], 1) + np.diag(bands[2, :-1], -1)


class WallTests(unittest.TestCase):
    def test_two_elements(self):
        _, u = fem.composite_wall(2)
        self.assertAlmostEqual(u[1], 1 / 6)
        self.assertAlmostEqual((1 - u[1]) / 0.5, 5 / 3)
        self.assertAlmostEqual(5 * u[1] / 0.5, 5 / 3)

    def test_joint_inside_an_element(self):
        self.assertLess(fem.wall_error(4), 1e-14)
        self.assertAlmostEqual(fem.wall_error(5), 0.065, places=3)
        ratio = fem.wall_error(33) / fem.wall_error(65)
        self.assertAlmostEqual(ratio, 65 / 33, delta=0.05)

    def test_brick_and_insulation(self):
        temperature = (4 * 20 + 0.4 * -10) / 4.4
        self.assertAlmostEqual(temperature, 17.27, places=2)
        self.assertAlmostEqual(4 * (20 - temperature), 10.9, places=1)
        self.assertAlmostEqual(30 / (0.2 / 0.8 + 0.1 / 0.04), 10.9, places=1)


class TheoryTests(unittest.TestCase):
    def test_poincare_constant(self):
        # Smallest |v'|^2 / |v|^2 for v(0) = 0 is (pi / 2)^2 on a unit interval.
        k, m = (dense(b)[1:, 1:] for b in fem.p1_matrices(np.linspace(0, 1, 101)))
        smallest = eigh(k, m, eigvals_only=True)[0]
        self.assertAlmostEqual(smallest**-0.5, 2 / pi, places=4)

    def test_constants(self):
        self.assertAlmostEqual(1 / min(1e-4, 1), 1e4)
        self.assertAlmostEqual((1e-4 / 1) ** 0.5, 0.01)


class TimeStepTests(unittest.TestCase):
    def test_largest_decay_rate(self):
        n = 40
        k, m = (dense(b) for b in fem.p1_matrices(np.linspace(0, 1, n + 1)))
        self.assertAlmostEqual(eigh(k, m, eigvals_only=True)[-1] / n**2, 12, places=6)
        lumped = np.diag(m.sum(axis=1))
        self.assertAlmostEqual(
            eigh(k, lumped, eigvals_only=True)[-1] / n**2, 4, places=6
        )

    def test_forward_euler_limit(self):
        n = 20
        stable = fem.heat_steps(n, 0.99 / 6 / n**2, 2000, theta=0.0)[1]
        self.assertLess(np.abs(stable[-1]).max(), 1.0)
        unstable = fem.heat_steps(n, 1.05 / 6 / n**2, 2000, theta=0.0)[1]
        self.assertGreater(np.abs(unstable[-1]).max(), 1e3)

    def test_ringing(self):
        rate_step = 12 * 10
        self.assertAlmostEqual(
            (1 - rate_step / 2) / (1 + rate_step / 2), -0.97, places=2
        )
        self.assertEqual(1 + rate_step, 121)
        self.assertAlmostEqual(10 / (1 / 6), 60)
        x, history = fem.heat_steps(20, 10 / 20**2, 3, theta=0.5)
        self.assertGreater(np.diff(history[-1])[9], 0)  # the zigzag at the middle
        _, history = fem.heat_steps(20, 10 / 20**2, 3, theta=1.0)
        self.assertTrue(np.all(np.diff(history[-1]) < 0))

    def test_undershoot(self):
        n = 20
        _, history = fem.heat_steps(n, 0.01 / n**2, 1, heated=True)
        self.assertAlmostEqual(history[-1].min(), -0.24, places=2)
        _, history = fem.heat_steps(n, 1 / 6 / n**2, 1, heated=True)
        self.assertGreater(history[-1].min(), -1e-14)
        _, history = fem.heat_steps(n, 0.01 / n**2, 1, lumped=True, heated=True)
        self.assertGreaterEqual(history[-1].min(), 0)

    def test_norm_decreases_and_integral_is_conserved(self):
        x, history = fem.heat_steps(20, 0.003, 30)
        mass = fem.p1_matrices(x)[1]
        products = np.array([fem.band_product(mass, u) for u in history])
        np.testing.assert_allclose(products.sum(axis=1), 0.5)
        self.assertTrue(np.all(np.diff(np.sum(products * history, axis=1)) < 0))

    def test_single_element(self):
        mass, stiffness = np.array([[2, 1], [1, 2]]) / 6, np.array([[1, -1], [-1, 1]])
        system = mass + 0.1 * stiffness
        np.testing.assert_allclose(system, [[13 / 30, 1 / 15], [1 / 15, 13 / 30]])
        u = np.linalg.solve(system, mass @ [1, 0])
        np.testing.assert_allclose(u, [0.727, 0.273], atol=5e-4)

    def test_steel_plate(self):
        self.assertAlmostEqual(25e-6 / (6 * 1.2e-5), 0.35, places=2)
        self.assertAlmostEqual(25e-6 / (2 * 1.2e-5), 1.04, places=2)


if __name__ == "__main__":
    unittest.main()
