"""Every number quoted in notes/numerical/high_order/intro.md."""

import importlib.util
import unittest
from math import cos, pi
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ALGORITHMS = Path(__file__).resolve().parents[1] / "scripts/algorithms"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ALGORITHMS / name / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


spectral = load("spectral_vs_finite_difference")
dg = load("dg_linear_advection")


def smooth_error(name, n):
    return spectral.max_error(
        spectral.methods()[name], spectral.smooth, spectral.smooth_derivative, n
    )


SECOND, FOURTH = "central FD, 2nd order", "central FD, 4th order"
FOURIER = "Fourier spectral"


class SpectralTests(unittest.TestCase):
    def test_points_for_six_digits(self):
        for name, n in ((SECOND, 5176), (FOURTH, 190), (FOURIER, 16)):
            self.assertLess(smooth_error(name, n), 1e-6)
            self.assertGreater(smooth_error(name, n - 2), 1e-6)
        self.assertAlmostEqual(5176**3 / 1e11, 1.4, places=1)
        self.assertEqual(16**3, 4096)
        self.assertAlmostEqual(5176**3 * 8 / 1e12, 1.1, places=1)
        self.assertAlmostEqual(10**0.5, 3.2, places=1)
        self.assertAlmostEqual(10**0.25, 1.8, places=1)

    def test_fourier_errors(self):
        self.assertAlmostEqual(smooth_error(FOURIER, 16) * 1e7, 1.8, delta=0.05)
        self.assertLess(smooth_error(FOURIER, 32), 1e-14)
        self.assertLess(smooth_error(FOURIER, 24), 1e-10)
        self.assertGreater(smooth_error(FOURIER, 22), 1e-10)

    def test_four_points(self):
        x = spectral.grid(4)
        u = np.sin(x) + np.cos(2 * x)
        np.testing.assert_allclose(u, [1, 0, 1, -2], atol=1e-12)
        exact = np.cos(x) - 2 * np.sin(2 * x)
        np.testing.assert_allclose(exact, [1, 0, -1, 0], atol=1e-12)
        np.testing.assert_allclose(spectral.fourier_derivative(u), exact, atol=1e-12)

    def test_kink(self):
        for n, peak in ((32, 1.36), (1024, 1.39)):
            slope = spectral.fourier_derivative(spectral.kink(spectral.grid(n)))
            self.assertAlmostEqual(slope.max(), peak, places=2)
        study = spectral.kink_study()
        for n, error in study.values():
            self.assertAlmostEqual(spectral.slopes(n, error)[-1], 0.5, places=1)
        last = {name: error[-1] for name, (_, error) in study.items()}
        self.assertEqual(max(last, key=last.get), FOURIER)

    def test_burgers(self):
        for dt in (0.002, 0.0005):
            t, energy = spectral.burgers(64, False, dt=dt)
            self.assertAlmostEqual(t[-1], 1.01, places=2)
            self.assertGreater(energy[-1], 100)
        t, energy = spectral.burgers(64, False)
        self.assertAlmostEqual(t[energy.argmin()], 0.8, delta=0.1)
        t, energy = spectral.burgers(64, True)
        self.assertTrue(np.all(np.diff(energy) < 0))
        reference = spectral.burgers(512, True)[1]
        self.assertLess(np.abs(energy - reference).max(), 0.01)

    def test_two_thirds_rule_removes_every_alias(self):
        # Products of kept modes must not land on a kept mode, also for n = 3 m.
        for n in (64, 96, 12, 8):
            kept = [k for k in range(-n // 2, n // 2) if abs(k) < n / 3]
            for a in kept:
                for b in kept:
                    if abs(a + b) >= n / 2:
                        alias = (a + b + n // 2) % n - n // 2
                        self.assertNotIn(alias, kept)

    def test_chebyshev(self):
        for n, error in ((8, 2.2e-4), (16, 1.9e-11), (20, None)):
            d, x = spectral.chebyshev(n)
            u = np.linalg.solve((d @ d)[1:-1, 1:-1], np.exp(4 * x[1:-1]))
            exact = (np.exp(4 * x) - x * np.sinh(4) - np.cosh(4)) / 16
            got = np.abs(u - exact[1:-1]).max()
            if error is None:
                self.assertLess(got, 1e-13)
            else:
                self.assertAlmostEqual(got / error, 1, delta=0.05)
        self.assertAlmostEqual(1 - cos(pi / 16), 0.019, places=3)
        self.assertEqual(2 / 16, 0.125)


class GalerkinTests(unittest.TestCase):
    def test_straight_lines_by_hand(self):
        solver = dg.DGAdvection(4, 1)
        c = np.array([[1.0, 0.0], [0.0, 0.0], [0.3, 0.2], [1.0, 0.0]])
        rate = solver.rhs(c) * solver.h
        np.testing.assert_allclose(rate[0], [0, 0], atol=1e-12)
        np.testing.assert_allclose(rate[1], [1, -3], atol=1e-12)
        np.testing.assert_allclose(rate[2], [-0.5, 3 * (0.6 - 0.5)], atol=1e-12)
        h = solver.h  # u = x on the first element, nothing arriving
        c = np.array([[h / 2, h / 2], [0, 0], [0, 0], [0, 0]])
        np.testing.assert_allclose(solver.rhs(c)[0], [-1, 0], atol=1e-12)

    def test_pulses(self):
        for elements, degree, peak in ((40, 1, 0.87), (20, 3, 0.99)):
            solver = dg.DGAdvection(elements, degree)
            c = solver.advance(solver.project(dg.pulses), dg.PERIOD)
            x, u = solver.evaluate(c)
            self.assertAlmostEqual(u[x < 0.45].max(), peak, places=2)
        self.assertAlmostEqual(u.min(), -0.10, places=2)
        self.assertAlmostEqual(u.max(), 1.10, places=2)

    def test_smooth_wave(self):
        _, study = dg.convergence_study()
        for degree, error in ((0, 5e-2), (1, 3e-5), (2, 5e-8), (3, 8e-11)):
            self.assertEqual(f"{study[degree][-1]:.0e}", f"{error:.0e}")
        ratio = study[1][5] / study[3][4]  # 256 unknowns each
        self.assertAlmostEqual(ratio / 5000, 1, delta=0.1)

    def test_energy(self):
        upwind = dg.energy_history("upwind")[1]
        self.assertAlmostEqual(1 - upwind[1], 0.02, delta=0.005)
        self.assertLess(upwind[1] - upwind[-1], 0.025)
        self.assertGreater(dg.energy_history("central")[1][-1], 0.999)

    def test_time_step(self):
        for degree in (1, 3):
            solver = dg.DGAdvection(20, degree)
            limit = solver.h / (2 * degree + 1)
            for dt, stable in ((0.75 * limit, True), (1.5 * limit, False)):
                c = solver.project(dg.pulses)
                for _ in range(200):
                    c = solver.ssp_rk3_step(c, dt)
                self.assertEqual(np.abs(c).max() < 2, stable)


class ExerciseTests(unittest.TestCase):
    def test_points_for_ten_digits(self):
        self.assertAlmostEqual(smooth_error(SECOND, 8192) * 1e7, 3.99, places=2)
        self.assertAlmostEqual(smooth_error(FOURTH, 1024) * 1e9, 1.17, places=2)
        second = 8192 * (3.99e-7 / 1e-10) ** 0.5
        fourth = 1024 * (1.17e-9 / 1e-10) ** 0.25
        self.assertAlmostEqual(second / 1e5, 5.2, places=1)
        self.assertAlmostEqual(fourth / 1e3, 1.9, places=1)
        self.assertAlmostEqual(second**3 / 1e17, 1.4, places=1)
        self.assertAlmostEqual(fourth**3 / 1e9, 7, delta=0.3)

    def test_aliases(self):
        x = spectral.grid(8)
        np.testing.assert_allclose(
            np.sin(3 * x) ** 2, 0.5 - 0.5 * np.cos(2 * x), atol=1e-12
        )
        x = spectral.grid(16)
        np.testing.assert_allclose(np.cos(11 * x), np.cos(5 * x), atol=1e-12)


if __name__ == "__main__":
    unittest.main()
