"""Every number quoted in the note on time integration."""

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


ti = load("algorithms/time_integrator_stability")


class NoteNumberTests(unittest.TestCase):
    def test_vortex(self):
        self.assertAlmostEqual(abs(1 + 0.5j), 1.118, places=3)
        self.assertAlmostEqual(1 - 1 / abs(1 - 0.5j), 0.106, places=3)
        self.assertAlmostEqual(2 * np.arctan(0.25), 0.490, places=3)
        for method, size in (
            ("Explicit Euler", 3.81), ("Implicit Euler", 0.26),
            ("Crank-Nicolson", 1.0), ("RK2", 1.098),
        ):  # fmt: skip
            self.assertAlmostEqual(abs(ti.orbit(method)[1][-1]), size, delta=5.1e-3)
        self.assertAlmostEqual(1 / abs(1 - 1j * np.pi), 0.30, places=2)

    def test_axis_limits(self):
        for name, real, imag in (
            ("Explicit Euler", 2, 0), ("RK2", 2, 0),
            ("RK3 (SSP)", 2.513, 1.732), ("RK4", 2.785, 2.828),
        ):  # fmt: skip
            self.assertAlmostEqual(-ti.real_axis_limit(name), real, delta=6e-4)
            self.assertAlmostEqual(ti.imaginary_axis_limit(name), imag, delta=6e-4)
        self.assertAlmostEqual(ti.multistep_growth("AB2", -0.999)[0], 1, delta=2e-3)
        self.assertGreater(ti.multistep_growth("AB2", -1.01)[0], 1)
        z = np.concatenate([-np.logspace(-2, 4, 30), 1j * np.logspace(-2, 4, 30)])
        self.assertLessEqual(ti.multistep_growth("BDF2", z).max(), 1 + 1e-12)

    def test_step_example(self):
        self.assertAlmostEqual(1e3 * 2.83 * 0.002 / 20, 0.28, places=2)
        self.assertAlmostEqual(2.785 / 4, 0.696, places=3)
        self.assertAlmostEqual(1e3 * 0.696 * 0.002**2 / 1.5e-5, 186, delta=0.5)
        self.assertAlmostEqual(1e6 * 0.696 * 1e-5**2 / 1.5e-5, 4.6, places=1)
        self.assertAlmostEqual(1e6 * 1e-6**2 / 1.5e-5, 0.07, places=2)
        growth = abs(ti.rk_stability_function("RK2", 0.1j)) - 1
        self.assertAlmostEqual(growth / (0.1**4 / 8), 1, places=2)

    def test_work(self):
        a, b, y0, exact = ti.order_test_problem()
        t, y = ti.integrate("Explicit Euler", a, b, y0, 2.0, 320)
        error = abs(y[-1] - exact(2.0))
        self.assertAlmostEqual(320 * error / 1e-4, 15000, delta=100)
        t, y = ti.integrate("RK4", a, b, y0, 2.0, 9)
        self.assertLess(abs(y[-1] - exact(2.0)), 1e-4)

    def test_stiff_problem(self):
        self.assertAlmostEqual((1 - 25) / (1 + 25), -0.923, places=3)
        self.assertAlmostEqual(ti.rk_stability_function("RK4", -50.0) / 2.4e5, 1, 2)
        a, b, y0, exact = ti.stiff_problem()
        for method in ("Implicit Euler", "BDF2"):
            t, y = ti.integrate(method, a, b, y0, 2.0, 40)
            self.assertLess(np.max(np.abs(y - exact(t))[3:]), 0.01)

    def test_exercises(self):
        limits = np.array([2.0, 2.513, 2.785]) / 4
        np.testing.assert_allclose(limits, [0.5, 0.628, 0.696], atol=5e-4)
        cost = np.array([1, 3, 4]) / (limits * 1e-3)
        np.testing.assert_allclose(cost, [2000, 4780, 5750], atol=8)
        self.assertAlmostEqual(np.log(1000) / -np.log(24 / 26), 86.3, places=1)
        self.assertAlmostEqual(ti.multistep_growth("BDF2", -50.0)[0], 0.0985, 4)
        self.assertEqual(np.ceil(np.log(1000) / -np.log(0.0985)), 3)
        self.assertAlmostEqual(1 / 51, 0.0196, places=4)
        self.assertEqual(np.ceil(np.log(1000) / np.log(51)), 2)
        self.assertAlmostEqual(1e3 * 0.001 / 15, 0.067, places=3)
        self.assertAlmostEqual(0.5 / (1e3 * 0.001 / 15), 7.5)
        r = ti.rk_stability_function("RK4", 1j)
        self.assertAlmostEqual(abs(r), 0.9939, places=4)
        self.assertAlmostEqual(np.angle(r), 0.9944, places=4)
        self.assertAlmostEqual(np.log(0.9) / np.log(abs(r)), 17.3, delta=0.1)
        self.assertLess(17.3 / (2 * np.pi), 3)


if __name__ == "__main__":
    unittest.main()
