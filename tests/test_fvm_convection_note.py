"""Every number quoted in notes/numerical/fvm/convection_schemes.md."""

import importlib.util
import unittest
from math import exp, sqrt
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


tvd = load("tvd_limiters_advection")
fvm = load("fvm_convection_diffusion_1d")


def edge_width(phi):
    """Standard width of the front across the diagonal of an n x n field."""
    n = len(phi)
    i = np.arange(n)
    s = ((2 * i + 1) / n - 1) / sqrt(2)
    weight = -np.diff(phi[i, n - 1 - i])
    middle = 0.5 * (s[1:] + s[:-1])
    mean = np.sum(weight * middle)
    return sqrt(np.sum(weight * (middle - mean) ** 2))


class SmearingTests(unittest.TestCase):
    def test_step_after_two_time_steps(self):
        phi = np.array([1.0, 1, 1, 0, 0, 0])
        for expected in ([1, 0.5, 0], [0.75, 0.25, 0]):
            phi[1:] = 0.5 * (phi[1:] + phi[:-1])
            start = 2 if expected[0] == 1 else 3
            np.testing.assert_allclose(phi[start : start + 3], expected)

    def test_gaussian_peak(self):
        diffusivity = 0.5 * 1 * 0.005 * 0.5
        self.assertAlmostEqual(diffusivity, 1.25e-3)
        self.assertAlmostEqual(diffusivity / 1.5e-5, 80, delta=5)
        predicted = sqrt(0.0025 / (0.0025 + 4 * diffusivity))
        self.assertAlmostEqual(predicted, 0.577, places=3)
        _, _, results = tvd.profile_test()
        for name, peak in (("upwind", 0.577), ("minmod", 0.86), ("van Leer", 0.93)):
            self.assertAlmostEqual(
                results[name]["phi"][:50].max(), peak, delta=0.005, msg=name
            )

    def test_diagonal_flow(self):
        phi, _ = tvd.diagonal_flow(40)
        table = [[0.5, 0.75, 0.875], [0.25, 0.5, 0.6875], [0.125, 0.3125, 0.5]]
        np.testing.assert_allclose(phi[:3, :3], table)
        coefficient = 1 / 40 / (2 * sqrt(2))
        self.assertAlmostEqual(coefficient, 8.8e-3, places=4)
        expected = sqrt(2 * coefficient * sqrt(0.5))
        self.assertAlmostEqual(expected, 0.112, places=3)
        self.assertAlmostEqual(edge_width(phi), expected, places=6)

    def test_limited_diagonal_flow(self):
        phi, iterations = tvd.diagonal_flow(40, tvd.psi_van_leer)
        self.assertEqual(iterations, 173)
        self.assertLess(edge_width(phi), 0.04)
        self.assertGreater(phi.min(), -1e-4)
        self.assertLess(phi.max(), 1 + 1e-4)
        self.assertEqual(tvd.diagonal_flow(80, tvd.psi_minmod)[1], 80)


class DuctTests(unittest.TestCase):
    def test_errors_and_iterations(self):
        for scheme, error in (("upwind", 9.7e-4), ("QUICK", 5.8e-6)):
            got = fvm.rms_error(1280, 2.5, scheme)
            self.assertAlmostEqual(got / error, 1, delta=0.01)
        self.assertAlmostEqual(fvm.solve(5, 2.5, "QUICK")[1][-1], 2.50, places=2)
        counts = [fvm.solve(n, u, "QUICK")[2] for u, n in fvm.CASES]
        self.assertEqual((min(counts), max(counts)), (10, 27))
        errors = {s: fvm.rms_error(5, 2.5, s) for s in ("upwind", "central", "QUICK")}
        self.assertEqual(min(errors, key=errors.get), "upwind")


class BarrierAndLimiterTests(unittest.TestCase):
    def test_lax_wendroff_weights(self):
        c = 0.5
        weights = [c * (1 + c) / 2, 1 - c**2, -c * (1 - c) / 2]
        np.testing.assert_allclose(weights, [3 / 8, 3 / 4, -1 / 8])
        k = np.array([-1, 0, 1])
        moments = [np.sum(weights * k**p) for p in range(3)]
        np.testing.assert_allclose(moments, [1, -c, c**2])

    def test_step_with_and_without_limiter(self):
        phi = np.array([1.0, 1, 1, 0, 0, 0])
        free = tvd.step(phi, tvd.psi_lax_wendroff, 0.5)
        np.testing.assert_allclose(free[2:4], [1.125, 0.375])
        limited = tvd.step(phi, tvd.psi_minmod, 0.5)
        np.testing.assert_allclose(limited[2:4], [1, 0.5])

    def test_table(self):
        _, n_steps, results = tvd.profile_test()
        self.assertEqual(n_steps, 400)
        for name, error, high, low, variation in (
            ("upwind", 0.165, 0.954, 0.024, 0.644),
            ("Lax-Wendroff", 0.069, 1.232, -0.231, 1.259),
            ("minmod", 0.049, 1, 0, 0.904),
            ("van Albada", 0.035, 1, 0, 0.929),
            ("van Leer", 0.028, 1, 0, 0.945),
            ("MC", 0.022, 1, 0, 0.959),
            ("superbee", 0.016, 1, 0, 0.972),
        ):
            row = results[name]
            got = (row["l1"], row["max"], row["min"], row["tv"][-1] / row["tv"][0])
            np.testing.assert_allclose(
                got, (error, high, low, variation), atol=5.5e-4, rtol=0, err_msg=name
            )

    def test_huge_gradient_ratio(self):
        # r = 1e200 made van Albada's r^2 overflow and returned nan.
        phi = np.array([-1.0, 0.0, 1e-200, 1e-200])
        for name in tvd.TVD_LIMITERS:
            with np.errstate(all="raise", under="ignore"):
                new = tvd.step(phi, tvd.LIMITERS[name], 0.5)
            self.assertTrue(np.all(np.isfinite(new)), name)


class ExerciseTests(unittest.TestCase):
    def test_face_values(self):
        far, up, down = 0.2, 0.6, 0.8
        self.assertAlmostEqual(1.5 * up - 0.5 * far, 0.8)
        self.assertAlmostEqual(0.75 * up + 0.375 * down - 0.125 * far, 0.725)
        r = np.array([(up - far) / (down - up)])
        for name, value in (("minmod", 0.7), ("van Leer", 0.733), ("superbee", 0.8)):
            got = up + 0.5 * tvd.LIMITERS[name](r)[0] * (down - up)
            self.assertAlmostEqual(got, value, places=3)
        for kappa, value in ((1, 0.7), (-1, 0.8), (0.5, 0.725)):
            got = up + (1 + kappa) / 4 * (down - up) + (1 - kappa) / 4 * (up - far)
            self.assertAlmostEqual(got, value)

    def test_shear_layer(self):
        coefficient = 0.01 / (2 * sqrt(2))
        self.assertAlmostEqual(coefficient, 3.5e-3, delta=5e-5)
        self.assertAlmostEqual(sqrt(2 * coefficient), 0.084, places=3)
        self.assertAlmostEqual(1e3 * sqrt(2 * 1.5e-5), 5.5, places=1)

    def test_gaussian_definition(self):
        self.assertAlmostEqual(tvd.profile(np.array([0.2]))[0], exp(-1))


if __name__ == "__main__":
    unittest.main()
