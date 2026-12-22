"""The exact solutions and every number quoted in the Navier-Stokes note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "navier_stokes_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


from scipy.optimize import brentq  # noqa: E402

exact = load("algorithms/exact_navier_stokes_solutions")
G = 9.81


class ScriptTests(unittest.TestCase):
    def test_couette_poiseuille(self):
        eta = np.linspace(0, 1, 2001)
        for pressure in (2, 0, -1, -3):
            u = exact.couette_poiseuille(eta, pressure)
            self.assertAlmostEqual(u[0], 0)
            self.assertAlmostEqual(u[-1], 1)
            curvature = np.diff(u, 2) / (eta[1] - eta[0]) ** 2
            np.testing.assert_allclose(curvature, -2 * pressure, atol=1e-6)
            self.assertAlmostEqual(np.trapezoid(u, eta), 0.5 + pressure / 6, places=5)
        self.assertAlmostEqual(float(exact.couette_poiseuille(2 / 3, -3)), 0)
        self.assertAlmostEqual(float(exact.couette_poiseuille(1e-6, -1)) / 1e-6, 0, 5)

    def test_diffusion_equation(self):
        y, t, nu, dy, dt = 2e-3, 4.0, 1e-6, 1e-5, 1e-3

        def u(y, t):
            return exact.stokes_first(y, t, nu)

        rate = (u(y, t + dt) - u(y, t - dt)) / (2 * dt)
        curvature = (u(y + dy, t) - 2 * u(y, t) + u(y - dy, t)) / dy**2
        self.assertAlmostEqual(rate / (nu * curvature), 1, places=4)

    def test_startup(self):
        eta = np.linspace(0, 1, 101)
        np.testing.assert_allclose(exact.channel_startup(eta, 0.0), 0, atol=1e-3)
        np.testing.assert_allclose(
            exact.channel_startup(eta, 5.0), 4 * eta * (1 - eta), atol=1e-9
        )
        self.assertAlmostEqual(float(exact.channel_startup(0.5, 0.002)), 0.016, 5)


class NoteNumberTests(unittest.TestCase):
    def test_nozzle_acceleration(self):
        a = (12.5**2 - 4) / 0.28
        self.assertAlmostEqual(a, 544, delta=0.5)
        self.assertAlmostEqual(a / G, 55, delta=0.6)

    def test_tube(self):
        self.assertAlmostEqual(100e-6 / 4e-3, 0.025)
        q = np.pi * 1e-12 * 100 / 8e-3
        self.assertAlmostEqual(q * 1e8, 3.93, places=2)
        self.assertAlmostEqual(q * 60e6, 2.4, places=1)
        self.assertAlmostEqual(998 * 0.0125 * 0.002 / 1e-3, 25, delta=0.1)
        self.assertAlmostEqual(1 - 0.9**4, 0.34, places=2)
        self.assertAlmostEqual(100 / (998 * G) * 100, 1.0, delta=0.03)

    def test_diffusion_lengths(self):
        reach = brentq(lambda s: exact.stokes_first(s, 1, 1) - 0.01, 1, 9)
        self.assertAlmostEqual(reach, 3.64, places=2)
        for nu, millimetres in ((1e-6, 28), (1.5e-5, 109)):
            self.assertAlmostEqual(
                1e3 * reach * np.sqrt(60 * nu), millimetres, delta=0.5
            )
        self.assertAlmostEqual(1 / reach**2 / 1.5e-5, 5030, delta=10)

    def test_startup_time(self):
        tau = brentq(lambda s: exact.channel_startup(0.5, s) - 0.95, 0.1, 1)
        self.assertAlmostEqual(tau, 0.307, places=3)
        self.assertAlmostEqual(tau * 4, 1.2, delta=0.05)

    def test_table_and_exercises(self):
        self.assertAlmostEqual(30 * 4 / 1.5e-5, 8e6)
        self.assertAlmostEqual(30e-6 * 1e-6 / 1e-6, 3e-5)
        self.assertAlmostEqual(2e-3 * 0.1 * -3 / 1e-6, -600)
        self.assertAlmostEqual(998 * G * 4e-8 / 2e-3, 0.196, places=3)
        self.assertAlmostEqual(998 * G * 8e-12 / 3e-3 * 1e5, 2.61, places=2)


if __name__ == "__main__":
    unittest.main()
