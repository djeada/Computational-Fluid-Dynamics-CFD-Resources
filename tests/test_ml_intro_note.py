"""Every number quoted in notes/machine_learning/intro.md."""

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


lp = load("plots/ml_learning_paradigms")


def two_means(values, first, second):
    """All centre pairs of k-means with two groups in one dimension."""
    values = np.array(values)
    path = [(first, second)]
    while True:
        a, b = path[-1]
        near = np.abs(values - a) <= np.abs(values - b)
        new = values[near].mean(), values[~near].mean()
        if np.allclose(new, path[-1]):
            return path[1:]
        path.append(new)


class IntroNoteTests(unittest.TestCase):
    def test_line(self):
        x, y = np.arange(1, 5), np.array([0.34, 0.31, 0.30, 0.27])
        w, b = np.polyfit(x, y, 1)
        self.assertAlmostEqual(w, -0.022)
        self.assertAlmostEqual(b, 0.36)
        self.assertLessEqual(np.abs(w * x + b - y).max(), 0.0061)
        self.assertAlmostEqual(w * 5 + b, 0.25)
        # Exercise 2
        x, y = np.arange(1, 6), np.append(y, 0.33)
        w, b = np.polyfit(x, y, 1)
        self.assertAlmostEqual(w, -0.006)
        self.assertAlmostEqual(b, 0.328)
        error = w * x + b - y
        self.assertAlmostEqual(error[4], -0.032)
        self.assertAlmostEqual(np.abs(error).max(), 0.034)

    def test_beyond_the_data(self):
        models = lp.extrapolation_models()
        angle, truth = models["angle"], lp.drag_coefficient(models["angle"])
        inside = angle <= 25
        expected = {
            "line": (0.006, 0.025),
            "quadratic": (0.003, 0.051),
            "gaussian process": (0.003, 0.034),
        }
        for name, (near, far) in expected.items():
            error = models[name] - truth
            self.assertAlmostEqual(np.sqrt(np.mean(error[inside] ** 2)), near, places=3)
            self.assertAlmostEqual(np.sqrt(np.mean(error[~inside] ** 2)), far, places=3)
        self.assertAlmostEqual(models["quadratic"][-1] - truth[-1], 0.11, places=2)
        i = np.argmin(np.abs(angle - 30))
        top = models["gaussian process"][i] + models["half width"][i]
        self.assertAlmostEqual(top, truth[i], delta=0.002)
        self.assertAlmostEqual(angle[np.argmax(truth)], 30, delta=1)

    def test_k_means(self):
        lift = (0.02, 0.05, 0.12, 0.30, 0.34)
        path = np.array(two_means(lift, 0.02, 0.05))
        expected = [(0.02, 0.2025), (0.035, 0.253), (0.063, 0.32)]
        np.testing.assert_allclose(path, expected, atol=5e-4)
        path = np.array(two_means(lift, 0.30, 0.34))  # Exercise 5
        np.testing.assert_allclose(path, [(0.1225, 0.34), (0.063, 0.32)], atol=5e-4)
        self.assertAlmostEqual(path[0].mean(), 0.231, places=3)

    def test_cost(self):
        self.assertAlmostEqual(lp.break_even(), 220.2)
        self.assertAlmostEqual(1e4 / lp.break_even(), 45, delta=0.5)

    def test_gaussian_process_and_reward(self):
        for x, mean, variance, tol in ((1, 0.60, 0.64, 5e-3), (3, 0.01, 0.9999, 2e-3)):
            k = np.exp(-(x**2) / 2)
            self.assertAlmostEqual(k / 1.01, mean, delta=tol)
            self.assertAlmostEqual(1 - k * k / 1.01, variance, delta=tol)
        self.assertAlmostEqual(0.5 + 0.1 * (1 + 0.9 * 0.8 - 0.5), 0.622)
        self.assertAlmostEqual(0.9**20, 0.12, places=2)
        self.assertAlmostEqual(0.99**20, 0.82, places=2)


if __name__ == "__main__":
    unittest.main()
