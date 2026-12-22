"""Every number quoted in notes/numerical/surrogates/kriging.md."""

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


ok = load("algorithms/kriging_interpolation")
cond = load("algorithms/condition_number_of_the_correlation_matrix")


def ordinary(xs, ys, theta, x):
    """Weights, prediction, bracket of the error and variance, Gaussian correlation."""
    xs, ys = np.array(xs, float), np.array(ys, float)
    n = len(xs)
    big = np.ones((n + 1, n + 1))
    big[:n, :n] = np.exp(-theta * (xs[:, None] - xs) ** 2)
    big[n, n] = 0
    r = np.append(np.exp(-theta * (x - xs) ** 2), 1)
    w = np.linalg.solve(big, r)
    inv = np.linalg.inv(big[:n, :n])
    beta = inv.sum(axis=0) @ ys / inv.sum()
    s2 = (ys - beta) @ inv @ (ys - beta) / n
    return w[:n], w[:n] @ ys, 1 - r @ w, s2


class KrigingNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x = np.linspace(0, 1, 9)
        cls.y = ok.test_function(cls.x)
        cls.fine = np.linspace(0, 1, ok.N_PREDICT)

    def error(self, theta):
        y_hat = ok.predict(self.fine, self.x, ok.fit(self.x, self.y, theta))[0]
        return ok.rmse(self.fine, y_hat)

    def test_two_samples(self):
        w, y_hat, bracket, s2 = ordinary((0, 1), (1, 3), 1, 0.25)
        np.testing.assert_allclose(w, (0.79, 0.21), atol=5e-3)
        self.assertAlmostEqual(y_hat, 1.415, places=3)
        self.assertAlmostEqual(bracket, 0.067, places=3)
        self.assertAlmostEqual(s2, 1.58, places=2)
        self.assertAlmostEqual(np.exp(-(0.75**2)), 0.570, places=3)
        self.assertAlmostEqual(np.exp(-(0.25**2)), 0.939, places=3)
        _, y_mid, b_mid, _ = ordinary((0, 1), (1, 3), 1, 0.5)
        self.assertAlmostEqual(y_mid, 2)
        self.assertAlmostEqual(b_mid, 0.126, places=3)
        self.assertAlmostEqual(np.sqrt(b_mid * s2), 0.45, places=2)

    def test_nine_samples(self):
        theta = ok.maximum_likelihood_theta(self.x, self.y)[2]
        self.assertAlmostEqual(theta, 2.03, delta=0.006)
        self.assertAlmostEqual(1 / theta, 0.49, places=2)
        for value, quoted in ((theta, 0.28), (1.75, 0.66), (5, 0.47), (2.5, 0.19)):
            self.assertAlmostEqual(self.error(value), quoted, delta=0.006)
        y_hat, mse = ok.predict(self.fine, self.x, ok.fit(self.x, self.y, theta))[:2]
        inside = np.abs(y_hat - ok.test_function(self.fine)) <= 2 * np.sqrt(np.maximum(mse, 0)) + 1e-6  # fmt: skip
        self.assertTrue(np.all(inside))

    def test_missed_valley(self):
        y = ok.test_function(ok.X_MISSED)
        theta = ok.maximum_likelihood_theta(ok.X_MISSED, y)[2]
        y_hat, mse = ok.predict(self.fine, ok.X_MISSED, ok.fit(ok.X_MISSED, y, theta))[:2]  # fmt: skip
        self.assertAlmostEqual(ok.rmse(self.fine, y_hat), 5.55, places=2)
        outside = np.abs(y_hat - ok.test_function(self.fine)) > 2 * np.sqrt(np.maximum(mse, 0)) + 1e-6  # fmt: skip
        self.assertAlmostEqual(np.mean(outside), 0.67, delta=0.01)

    def test_conditioning(self):
        lags = cond.lag_matrix(10)
        self.assertAlmostEqual(
            np.linalg.cond(cond.gaussian(lags, 1)) / 1e14, 3.4, delta=0.5
        )
        self.assertAlmostEqual(
            np.linalg.cond(cond.cubic_spline(lags, 1)) / 1e4, 2.8, places=1
        )
        # this spline reaches twice as far as the cubic correlation of the note
        h = np.linspace(0, 2.5, 200)
        spline, cubic = cond.cubic_spline(h, 1.0), ok.cubic_correlation(h, 1.0)
        self.assertAlmostEqual(h[spline > 1e-9].max(), 2.0, delta=0.02)
        self.assertAlmostEqual(h[cubic > 1e-9].max(), 1.0, delta=0.02)

    def test_exercises(self):
        self.assertAlmostEqual(np.exp(-10 * 0.125**2), 0.8553, places=4)
        self.assertAlmostEqual(np.exp(-2.5), 0.0821, places=4)
        self.assertAlmostEqual(np.sqrt(np.log(2) / 10), 0.2633, places=4)
        _, y_hat, _, s2 = ordinary((0, 1), (1, 3), 4, 0.25)
        _, _, b, _ = ordinary((0, 1), (1, 3), 4, 0.5)
        self.assertAlmostEqual(y_hat, 1.314, places=3)
        self.assertAlmostEqual(s2, 1.019, places=3)
        self.assertAlmostEqual(b, 0.773, places=3)
        self.assertAlmostEqual(np.sqrt(b * s2), 0.89, places=2)
        for theta, quoted in ((1, -0.386), (4, -0.018)):
            rho = np.exp(-theta)
            self.assertAlmostEqual(
                0.5 * np.log((1 - rho) / (1 + rho)), quoted, places=3
            )
        values = ok.cubic_correlation(np.arange(5) / 8, 2.5)
        np.testing.assert_allclose(values, (1, 0.59717, 0.10547, 0.00049, 0), atol=6e-6)
        w = ordinary((0, 0.5, 1), (1, 2, 2), 2, 0.25)[0]
        np.testing.assert_allclose(w, (0.484, 0.677, -0.161), atol=6e-4)


if __name__ == "__main__":
    unittest.main()
