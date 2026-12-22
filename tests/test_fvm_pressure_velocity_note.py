"""Every number quoted in notes/numerical/fvm/pressure_velocity_coupling.md."""

import importlib.util
import unittest
from math import acos, pi, sin, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    spec = importlib.util.spec_from_file_location(path.name, path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


checker = load(SCRIPTS / "plots/checkerboard_pressure")
nozzle = load(SCRIPTS / "algorithms/simple_1d_nozzle")


def correct_pipe(faces, inflow=1.0, d=0.5):
    """Pressure correction for three cells; p' = 0 at the outlet face."""
    u = np.array(faces)
    source = -np.diff(np.r_[inflow, u])
    matrix = d * np.array([[1, -1, 0], [-1, 2, -1], [0, -1, 2]])
    p = np.linalg.solve(matrix, source)
    return source, p, u - d * np.diff(np.r_[p, 0.0])


def bracket(p_w, p_p, p_n, p_nn, dx=1.0):
    """Direct minus averaged pressure gradient at a face."""
    averaged = 0.5 * ((p_n - p_w) / (2 * dx) + (p_nn - p_p) / (2 * dx))
    return (p_n - p_p) / dx - averaged


class CheckerboardTests(unittest.TestCase):
    def test_cavity(self):
        for n, rhie_chow, zigzag in (
            (16, False, 0.422),
            (32, False, 0.420),
            (16, True, 0.039),
            (32, True, 0.010),
        ):
            u, v, p = checker.solve_cavity(n, rhie_chow)
            self.assertAlmostEqual(
                checker.roughness(p[n // 2]), zigzag, delta=6e-4, msg=(n, rhie_chow)
            )
            if n == 16:
                speed = -0.2005 if rhie_chow else -0.1992
                self.assertAlmostEqual(u[:, n // 2].min(), speed, places=4)
            # Mirror symmetry of creeping flow about x = 1/2.
            np.testing.assert_allclose(u, u[:, ::-1], atol=1e-7)
            np.testing.assert_allclose(v, -v[:, ::-1], atol=1e-7)

    def test_cavity_velocity_converges(self):
        # Exact minimum on the centre line of the Stokes cavity: about -0.2075.
        lowest = [checker.solve_cavity(n)[0][:, n // 2].min() for n in (17, 51)]
        self.assertLess(abs(lowest[1] + 0.2075), 0.001)
        self.assertLess(abs(lowest[1] + 0.2075), abs(lowest[0] + 0.2075))

    def test_rhie_chow_bracket(self):
        for dx in (1.0, 0.5):
            cubic = [(k * dx) ** 3 for k in (-1, 0, 1, 2)]
            self.assertAlmostEqual(bracket(*cubic, dx), -1.5 * dx**2)
            self.assertAlmostEqual(bracket(-1, 1, -1, 1, dx), -2 / dx)

    def test_eigenvalues(self):
        for theta, wide, compact in (
            (pi / 4, 0.5, 0.586),
            (pi / 2, 1, 2),
            (3 * pi / 4, 0.5, 3.414),
            (pi, 0, 4),
        ):
            self.assertAlmostEqual(-checker.symbol_wide(theta, 1), wide, places=3)
            self.assertAlmostEqual(-checker.symbol_compact(theta, 1), compact, places=3)
        theta = 2 * acos(sqrt(0.9))
        self.assertAlmostEqual(theta, 0.644, places=3)
        self.assertAlmostEqual(sin(theta) ** 2 / (4 * sin(theta / 2) ** 2), 0.9)
        self.assertAlmostEqual(2 * pi / theta, 9.8, places=1)


class SimpleTests(unittest.TestCase):
    def test_pipe_by_hand(self):
        source, p, u = correct_pipe([1.2, 0.7, 1.1])
        np.testing.assert_allclose(source, [-0.2, 0.5, -0.4])
        np.testing.assert_allclose(p, [0, 0.4, -0.2], atol=1e-12)
        np.testing.assert_allclose(u, 1)

    def test_pipe_exercise(self):
        source, p, u = correct_pipe([0.9, 1.3, 1.0])
        np.testing.assert_allclose(source, [0.1, -0.4, 0.3])
        np.testing.assert_allclose(p, [-0.4, -0.6, 0], atol=1e-12)
        np.testing.assert_allclose(u, 1)

    def test_iterations(self):
        for variant, alpha_u, alpha_p, count in (
            ("SIMPLE", 0.7, 0.3, 68),
            ("SIMPLEC", 0.7, 1.0, 62),
            ("SIMPLE", 0.75, 0.5, 45),
            ("SIMPLE", 0.7, 0.05, 379),
        ):
            result = nozzle.solve_nozzle(33, alpha_u, alpha_p, variant)
            self.assertTrue(result.converged)
            self.assertEqual(result.iterations, count)
        self.assertFalse(nozzle.solve_nozzle(33, 0.8, 0.8).converged)
        counts = nozzle.iteration_map()
        self.assertEqual(counts.size, 160)
        self.assertEqual(np.nanmin(counts), 45)

    def test_nozzle_mass_flow(self):
        exact = nozzle.exact_mass_flow()
        self.assertAlmostEqual(exact, 0.4472, places=4)
        for n, percent in ((5, 37.0), (9, 17.7), (17, 8.6), (33, 4.3)):
            result = nozzle.solve_nozzle(n)
            error = 100 * (result.mass_flow.mean() / exact - 1)
            self.assertAlmostEqual(error, percent, delta=0.06)
            if n == 5:
                self.assertAlmostEqual(result.mass_flow.mean(), 0.6125, places=4)
                self.assertLess(np.ptp(result.mass_flow), 1e-6)
                self.assertAlmostEqual(result.p[2], 8.38, places=2)


class ExerciseTests(unittest.TestCase):
    def test_nozzle_pressure(self):
        self.assertAlmostEqual(0.4472 / 0.3, 1.491, places=3)
        self.assertAlmostEqual(nozzle.exact_pressure(1.0), 8.89, places=2)
        self.assertAlmostEqual(0.6125 / 0.3, 2.042, places=3)
        self.assertAlmostEqual(nozzle.exact_pressure(1.0, 0.6125), 7.92, places=2)

    def test_cavity_time_step(self):
        cavity = load(SCRIPTS / "simulations/lid_driven_cavity")
        self.assertEqual((cavity.TIME_STEP, cavity.N_POINTS), (1e-3, 129))
        self.assertEqual(cavity.N_PRESSURE_POISSON_ITERATIONS, 50)
        self.assertAlmostEqual(1e-3 * 128, 0.128)
        self.assertAlmostEqual(0.01 * 1e-3 * 128**2, 0.164, places=3)
        self.assertAlmostEqual(0.01 * 1e-3 * 256**2, 0.66, places=2)
        self.assertAlmostEqual(15 / 1e-3 * 50, 750_000)


if __name__ == "__main__":
    unittest.main()
