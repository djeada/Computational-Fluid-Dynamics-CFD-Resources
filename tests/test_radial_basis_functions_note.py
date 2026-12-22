"""Every number quoted in notes/numerical/surrogates/radial_basis_functions.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rbf = load("algorithms/radial_basis_functions")
shape = load("plots/rbf_shape_parameter_tradeoff")


class RadialBasisFunctionsNoteTests(unittest.TestCase):
    def setUp(self):
        self.a = np.array([[1, np.exp(-1)], [np.exp(-1), 1]])
        self.y = np.array([1.0, 2.0])

    def test_two_bumps(self):
        c = np.linalg.solve(self.a, self.y)
        np.testing.assert_allclose(c, (0.3056, 1.8876), atol=6e-5)
        self.assertAlmostEqual(c[1] * np.exp(-1), 0.694, places=3)
        self.assertAlmostEqual(np.exp(-0.25) * c.sum(), 1.708, places=3)
        self.assertAlmostEqual(c[0] * np.exp(-16) + c[1] * np.exp(-9), 0.0002, places=4)

    def test_kernels(self):
        x = np.linspace(0, 1, rbf.N_SAMPLES)
        fine = np.linspace(0, 1, rbf.N_PREDICT)
        truth = rbf.test_function(fine)
        results = rbf.interpolate_all(x, rbf.test_function(x), fine)
        errors = {k: np.sqrt(np.mean((np.asarray(v) - truth) ** 2)) for k, v in results.items()}  # fmt: skip
        self.assertEqual(min(errors, key=errors.get), "Gaussian")
        self.assertAlmostEqual(min(errors.values()), 0.30, places=2)
        self.assertAlmostEqual(max(errors.values()), 0.80, places=2)

    def test_width(self):
        centres, values, points, truth = shape.make_data()[:4]
        phi = shape.KERNELS["Gaussian"]
        far, near = shape.distance_matrix(points, centres), shape.distance_matrix(centres, centres)  # fmt: skip

        def error(eps):
            w = np.linalg.solve(phi(near, eps), values)
            return np.sqrt(np.mean((phi(far, eps) @ w - truth) ** 2))

        self.assertAlmostEqual(error(4.645), 0.018, places=3)
        self.assertAlmostEqual(error(3.900), 0.026, places=3)
        self.assertAlmostEqual(error(30), 0.43, places=2)
        self.assertAlmostEqual(np.linalg.cond(phi(near, 4.645)) / 1e3, 8.3, delta=0.2)
        self.assertGreater(np.linalg.cond(phi(near, 0.8)), 1e16)
        self.assertAlmostEqual(0.026 / 0.0179, 1.5, places=1)

    def test_noise(self):
        fine = np.linspace(0, 1, rbf.N_PREDICT)
        draws = [rbf.smooth_noisy_data(s) for s in range(rbf.N_NOISE_DRAWS)]
        errors = [rbf.noisy_errors(d[0], d[2], fine) for d in draws]
        rough = np.array([e["interpolated"] for e in errors])
        smooth = np.array([e["smoothed"] for e in errors])
        self.assertAlmostEqual(np.median(rough), 1.18, places=2)
        self.assertAlmostEqual(np.median(smooth), 0.68, places=2)
        self.assertTrue(np.all(smooth < rough))
        self.assertAlmostEqual(rough[rbf.SEED], 0.96, places=2)
        self.assertAlmostEqual(smooth[rbf.SEED], 0.74, places=2)
        self.assertAlmostEqual(draws[rbf.SEED][4], 0.056, places=3)

    def test_same_curve_as_kriging(self):
        x = np.array([0.0, 0.4, 1.0])
        y = np.array([1.0, 3.0, 2.0])
        a = np.exp(-3 * (x[:, None] - x) ** 2)
        r = np.exp(-3 * (0.7 - x) ** 2)
        one = np.ones(3)
        inv = np.linalg.inv(a)
        beta = one @ inv @ y / (one @ inv @ one)
        kriging = beta + r @ inv @ (y - beta)
        full = np.block([[a, one[:, None]], [one[None], np.zeros((1, 1))]])
        self.assertAlmostEqual(kriging, np.append(r, 1) @ np.linalg.solve(full, np.append(y, 0)))  # fmt: skip

    def test_exercises(self):
        x = np.array([0.0, 1.0, 3.0])
        c = np.linalg.solve(np.abs(x[:, None] - x), [1, 2, 0])
        np.testing.assert_allclose(c, (2 / 3, -1, 2 / 3))
        self.assertAlmostEqual(np.abs(2 - x) @ c, 1)
        g = np.linspace(0, 1, 6)
        for eps, quoted in ((1, 3.4e6), (10, 1.07), (100, 1.0)):
            value = np.linalg.cond(np.exp(-((eps * (g[:, None] - g)) ** 2)))
            self.assertAlmostEqual(value / quoted, 1, delta=0.01)
        cubic = np.linalg.solve(np.abs(g[:, None] - g) ** 3, 2 * g)
        np.testing.assert_allclose(cubic, (9.010, -15.179, 3.447, 1.392, -9.015, 4.216), atol=6e-4)  # fmt: skip
        self.assertAlmostEqual(np.abs(0.1 - g) ** 3 @ cubic, 0.2421, places=4)
        self.assertAlmostEqual(np.linalg.cond(self.a), 2.164, places=3)
        for lam, coef, cond in ((0.1, (0.3389, 1.7048), 2.005), (1, (0.3271, 0.9398), 1.451)):  # fmt: skip
            m = self.a + lam * np.eye(2)
            c = np.linalg.solve(m, self.y)
            np.testing.assert_allclose(c, coef, atol=6e-5)
            np.testing.assert_allclose(self.y - self.a @ c, lam * c)
            self.assertAlmostEqual(np.linalg.cond(m), cond, places=3)


if __name__ == "__main__":
    unittest.main()
