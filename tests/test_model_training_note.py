"""Numbers quoted in the note on training drag surrogates."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import norm

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "model_training_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


drag = load("plots/drag_coefficient_prediction")


def wrong_order(difference, sigma, rho=0.0):
    return norm.cdf(-difference / (sigma * np.sqrt(2 * (1 - rho))))


class ScriptTests(unittest.TestCase):
    def test_models_a_and_b(self):
        cd, a, b = drag.generate_data()
        self.assertAlmostEqual(drag.metrics(cd, a)["r2"], 0.9998, places=4)
        self.assertAlmostEqual(drag.metrics(cd, b)["r2"], 0.9979, places=4)
        # The script counts in 0.0001; the note uses the coefficient itself.
        self.assertEqual(drag.COUNT, 1e-4)
        self.assertAlmostEqual(np.sqrt(np.mean((a - cd) ** 2)), 0.0003, places=5)
        self.assertAlmostEqual((b - cd).max(), 0.0023, delta=5e-5)
        self.assertAlmostEqual((b - cd).min(), -0.0017, delta=8e-5)


class HandCalculationTests(unittest.TestCase):
    def test_order(self):
        self.assertAlmostEqual(wrong_order(5, 3), 0.12, places=2)
        self.assertAlmostEqual(wrong_order(2, 3), 0.32, places=2)
        self.assertAlmostEqual(wrong_order(5, 3, 0.8), 0.004, places=3)
        self.assertAlmostEqual(wrong_order(5, 4, 0.75), 0.039, places=3)
        self.assertAlmostEqual(wrong_order(5, 4), 0.19, places=2)

    def test_learning_the_difference(self):
        self.assertAlmostEqual(6 * np.sqrt(0.2), 2.7, places=1)
        self.assertAlmostEqual(1 - (2.7 / 25) ** 2, 0.988, places=3)

    def test_weights_in_the_loss(self):
        self.assertAlmostEqual(0.03**2 / 0.003**2, 100)
        self.assertAlmostEqual(4e-4 / 0.006**2, 11, delta=0.2)

    def test_true_errors(self):
        self.assertAlmostEqual(np.sqrt(49 - 25), 4.9, places=1)
        self.assertAlmostEqual(np.sqrt(36 - 25), 3.3, places=1)


if __name__ == "__main__":
    unittest.main()
