"""Every number quoted in the finite-difference introduction, notes/numerical/fdm/intro.md."""

import importlib.util
import unittest
from math import cos, pi, sin
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/algorithms/finite_difference_stencils/main.py"
spec = importlib.util.spec_from_file_location("finite_difference_stencils", PATH)
fd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fd)

ALPHA = 1.2e-5  # steel [m^2/s]


def poisson_on(x):
    """Largest truncation error and largest error of the wall problem on nodes x."""
    n = len(x) - 1
    a = np.zeros((n + 1, n + 1))
    a[0, 0] = a[n, n] = 1.0
    for i in range(1, n):
        nodes = [i - 1, i, i + 1]
        a[i, nodes] = -fd.fornberg_weights(x[i], x[nodes], 2)[:, 2]
    exact = np.sin(pi * x)
    f = pi**2 * exact
    f[[0, n]] = 0.0
    return np.abs(a @ exact - f).max(), np.abs(np.linalg.solve(a, f) - exact).max()


class SlopeTests(unittest.TestCase):
    def test_three_chords(self):
        table = {
            0.5: (-0.2283, 0.1838, -0.02223),
            0.25: (-0.1102, 0.0990, -0.00561),
            0.125: (-0.0539, 0.0511, -0.00141),
        }
        for h, quoted in table.items():
            for offsets, value in zip(((0, 1), (-1, 0), (-1, 0, 1)), quoted):
                error = fd.apply_stencil(np.sin, 1.0, h, offsets) - cos(1)
                self.assertAlmostEqual(error, value, delta=6e-5)
        self.assertAlmostEqual(-0.125 * sin(1), -0.1052, places=4)
        self.assertAlmostEqual(-(0.25**2) / 6 * cos(1), -0.00563, places=5)

    def test_round_off_floor(self):
        errors = fd.pointwise_errors()
        forward = errors["forward, 1st order"]
        self.assertLess(abs(forward.min() / 9.5e-9 - 1), 0.5)
        self.assertAlmostEqual(np.log10(fd.H_VALUES[forward.argmin()]), -8, delta=0.6)
        self.assertLess(errors["central, 4th order"].min(), 1e-12)


class WallTests(unittest.TestCase):
    def test_five_nodes(self):
        rhs = pi**2 / 16 * np.array([sin(pi / 4), 1.0])
        np.testing.assert_allclose(rhs, [0.4362, 0.6169], atol=5e-5)
        _, phi = fd.solve_poisson(4)
        np.testing.assert_allclose(
            phi, [0, 0.7446, 1.0530, 0.7446, 0], atol=5e-5, rtol=0
        )
        for n, error in ((8, 1.30e-2), (16, 3.22e-3), (32, 8.04e-4)):
            self.assertAlmostEqual(fd.poisson_error(n) / error, 1, delta=5e-3)

    def test_stability_bound(self):
        tau = pi**4 / 16 / 12
        self.assertAlmostEqual(tau, 0.507, places=3)
        self.assertAlmostEqual(tau / 8, 0.063, places=3)
        for n in (4, 10, 32):
            a = n**2 * (2 * np.eye(n - 1) - np.eye(n - 1, k=1) - np.eye(n - 1, k=-1))
            self.assertLessEqual(np.abs(np.linalg.inv(a)).sum(axis=1).max(), 0.125001)

    def test_boundary_treatments(self):
        _, phi = fd.solve_poisson(4, "two-point")
        np.testing.assert_allclose(phi, [0, 0.4362, 0.4362], atol=5e-5, rtol=0)
        _, phi = fd.solve_poisson(4, "ghost")
        np.testing.assert_allclose(phi, [0, 0.7446, 1.0530], atol=5e-5, rtol=0)
        for n, error in ((16, 0.151), (32, 0.076)):
            self.assertAlmostEqual(fd.poisson_error(n, "two-point"), error, delta=5e-4)

    def test_sudden_change_of_spacing(self):
        for n, tau, error in (
            (16, 0.178, 3.05e-3),
            (32, 0.098, 7.62e-4),
            (64, 0.052, 1.91e-4),
        ):
            widths = np.r_[np.ones(n // 2), 2 * np.ones(n // 2)]
            x = np.r_[0, np.cumsum(widths)] / widths.sum()
            got_tau, got_error = poisson_on(x)
            self.assertAlmostEqual(got_tau, tau, delta=5e-4)
            self.assertAlmostEqual(got_error / error, 1, delta=5e-3)


class PlateAndRodTests(unittest.TestCase):
    def test_plate(self):
        top, bottom = np.linalg.solve([[3, -1], [-1, 3]], [100, 0])
        self.assertAlmostEqual(top, 37.5)
        self.assertAlmostEqual(bottom, 12.5)

        def exact(x, y):
            k = np.arange(1, 60, 2) * pi
            series = np.sin(k * x) * np.sinh(k * y) / np.sinh(k)
            return np.sum(400 / k * series)

        self.assertAlmostEqual(exact(1 / 3, 2 / 3), 38.07, places=2)
        self.assertAlmostEqual(exact(1 / 3, 1 / 3), 11.93, places=2)
        self.assertAlmostEqual(4 / (pi * 0.01) ** 2, 4000, delta=60)

    def test_explicit_limit(self):
        self.assertAlmostEqual(25e-6 / (2 * ALPHA), 1.04, places=2)
        saw = np.r_[0, (-1.0) ** np.arange(9), 0]
        for r, factor in ((0.45, -0.8), (0.55, -1.2)):
            middle = fd.heat_ftcs(saw, r, 1)[5] / saw[5]
            self.assertAlmostEqual(middle, factor)


class ExerciseTests(unittest.TestCase):
    def test_channel(self):
        h, mu, drop = 5e-4, 1e-3, 3.0
        a = np.array([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
        u = np.linalg.solve(a, np.full(3, h**2 * drop / mu))
        np.testing.assert_allclose(u, [1.125e-3, 1.5e-3, 1.125e-3])
        self.assertAlmostEqual(h * u.sum(), 1.875e-6)
        self.assertAlmostEqual(drop * 8e-9 / (12 * mu), 2.0e-6)

    def test_steps_for_a_given_error(self):
        forward, central = 2e-4 / sin(1), (6e-4 / cos(1)) ** 0.5
        self.assertAlmostEqual(forward, 2.4e-4, delta=5e-6)
        self.assertAlmostEqual(central, 0.033, delta=5e-4)
        self.assertAlmostEqual(central / forward, 140, delta=2)

    def test_noisy_derivative(self):
        h = 3e-6 ** (1 / 3)
        self.assertAlmostEqual(h, 0.0144, places=4)
        self.assertAlmostEqual(h**2 / 6 + 1e-6 / h, 1.0e-4, delta=5e-6)

    def test_unequal_spacing(self):
        weights = fd.fornberg_weights(0.0, [-1.0, 0.0, 2.0], 2)[:, 2]
        self.assertAlmostEqual(weights @ [-1, 0, 8], 2.0)

    def test_rod_steps(self):
        self.assertAlmostEqual(60 / (4e-6 / (2 * ALPHA)), 360)
        self.assertAlmostEqual(60 / (1e-6 / (2 * ALPHA)), 1440)
        self.assertAlmostEqual(4e-6 / (4 * ALPHA), 0.083, places=3)


if __name__ == "__main__":
    unittest.main()
