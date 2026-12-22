"""Numbers quoted in the note on modeling flow dynamics."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "flow_dynamics_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sindy = load("algorithms/sindy_lorenz")


class ScriptTests(unittest.TestCase):
    def test_divergence_of_the_two_systems(self):
        Xi, exponents = sindy.fit_lorenz()
        truth = sindy.true_coefficients(exponents)
        np.testing.assert_array_equal(Xi != 0, truth != 0)
        used = truth != 0
        self.assertLess(np.max(np.abs(Xi[used] / truth[used] - 1)), 0.0022)
        self.assertEqual(Xi.shape, (20, 3))
        self.assertEqual(len(sindy.training_record()), 5000)

    def test_threshold_window(self):
        thresholds = np.array([0.05, 0.1, 0.65, 0.97])
        terms, errors = sindy.threshold_study(thresholds=thresholds)
        self.assertGreater(terms[0], 7)
        np.testing.assert_array_equal(terms[1:3], 7)
        self.assertLess(errors[1], 0.001)
        self.assertAlmostEqual(errors[3], 0.55, delta=0.01)

    def test_noise(self):
        raw, smooth = sindy.noise_study(np.array([0.1, 0.3]))
        np.testing.assert_array_equal(raw, [7, 0])
        np.testing.assert_array_equal(smooth, [9, 2])
        spread = sindy.training_record().std(axis=0)
        self.assertAlmostEqual(0.1 / spread.mean(), 0.01, delta=0.003)

    def test_rollouts(self):
        study = sindy.rollout_study()
        for degree, error, time in (
            (1, 0.125, 0.04),
            (2, 0.0075, 0.22),
            (3, 2.6e-4, 3.18),
        ):
            self.assertAlmostEqual(study["one_step"][degree] / error, 1, delta=0.03)
            apart = sindy.divergence_time(
                study["t"], study["truth"], study["rollout"][degree]
            )
            self.assertAlmostEqual(apart, time, places=2)


class HandCalculationTests(unittest.TestCase):
    def test_koopman(self):
        c = 1 / (0.5 - 0.81)
        self.assertAlmostEqual(c, -3.226, places=3)
        x, y = 0.7, -0.4
        x1, y1 = 0.9 * x, 0.5 * y + x**2
        self.assertAlmostEqual(y1 + c * x1**2, 0.5 * (y + c * x**2))

    def test_exercise_koopman(self):
        x, y = 1.0, 0.0
        for _ in range(10):
            x, y = 0.8 * x, 0.9 * y + 0.2 * x**2
        self.assertAlmostEqual(y, 0.259, places=3)

    def test_sindy_by_hand(self):
        x, rate = np.array([1.0, 2, 3]), np.array([0.7, 0.9, 0.6])
        A = np.column_stack([x, x**2])
        np.testing.assert_allclose(A.T @ A, [[14, 36], [36, 98]])
        xi = np.linalg.solve(A.T @ A, A.T @ rate)
        np.testing.assert_allclose(xi, [0.95, -0.25])
        np.testing.assert_allclose(A @ xi, rate)
        self.assertAlmostEqual(x @ rate / (x @ x), 0.307, places=3)

    def test_growth_of_errors(self):
        self.assertAlmostEqual(0.1 * (1.02**100 - 1) / 0.02, 31, delta=0.3)
        self.assertAlmostEqual(np.log(2) / 0.906, 0.77, places=2)
        self.assertAlmostEqual(np.log(100) / 0.906, 5.1, places=1)
        self.assertAlmostEqual(np.log(6) / np.log(1.05), 36.7, places=1)

    def test_derivative_noise(self):
        self.assertAlmostEqual(0.1 / (np.sqrt(2) * 0.002), 35, delta=0.5)
        self.assertAlmostEqual(0.1 * np.sqrt(130) / 12 / 0.002, 48, delta=0.6)
        self.assertAlmostEqual(0.02 / np.sqrt(2), 0.0141, places=4)
        self.assertAlmostEqual((0.0141 / 0.1) ** 2 / 6, 0.0033, places=4)


if __name__ == "__main__":
    unittest.main()
