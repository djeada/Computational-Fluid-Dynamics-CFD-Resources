"""Every number quoted in notes/machine_learning/fundamentals/training_and_validation.md."""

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


bv = load("plots/bias_variance_tradeoff")
mlp = load("algorithms/mlp_regression")


def rms(values):
    return np.sqrt(np.mean(np.square(values)))


class TrainingAndValidationNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = bv.compute_curves()

    def test_four_points(self):
        x, y = np.arange(4.0), np.array([1.0, 3.0, 2.0, 4.0])
        expected = {0: (1.12, 1.49), 1: (0.67, 1.15), 3: (0, 4.47)}
        for degree, (training, honest) in expected.items():
            matrix = np.vander(x, degree + 1)
            fitted = matrix @ np.linalg.lstsq(matrix, y, rcond=None)[0]
            self.assertAlmostEqual(rms(fitted - y), training, delta=5e-3)
            left_out = []
            for i in range(4):
                keep = np.arange(4) != i
                coef = np.linalg.lstsq(matrix[keep], y[keep], rcond=None)[0]
                if degree == 3:  # the parabola through the three others
                    coef = np.append(0, np.polyfit(x[keep], y[keep], 2))
                left_out.append(matrix[i] @ coef - y[i])
            self.assertAlmostEqual(rms(left_out), honest, delta=5e-3)
            if degree == 3:
                self.assertAlmostEqual(left_out[0] + y[0], 7)
            else:
                hat = matrix @ np.linalg.pinv(matrix)
                np.testing.assert_allclose((fitted - y) / (1 - np.diag(hat)), left_out)
                self.assertAlmostEqual(np.trace(hat), degree + 1)
            if degree == 1:
                np.testing.assert_allclose(np.diag(hat), (0.7, 0.3, 0.3, 0.7))
        np.testing.assert_allclose(np.polyfit(x, y, 1), (0.8, 1.3))

    def test_polynomials(self):
        c = self.curves
        for key, degree, value in (
            ("train", 0, 0.76),
            ("train", 15, 0.04),
            ("train", 7, 0.09),
            ("val", 7, 0.23),
        ):
            self.assertAlmostEqual(c[key][degree], value, places=2)
        self.assertEqual(np.argmin(c["cv"]), 7)
        self.assertEqual(np.argmin(np.add(c["bias2"], c["variance"])), 7)
        np.testing.assert_allclose(c["bias2"][[0, 7]], (0.53, 0.002), atol=5e-3)
        np.testing.assert_allclose(c["variance"][[0, 15]], (0.002, 0.37), atol=5e-3)

    def test_split_by_car(self):
        table = bv.leakage_study()
        np.testing.assert_allclose(table[2], (2.1, 6.2, 5.9), atol=0.06)
        np.testing.assert_allclose(table[[0, 4], 2], (8.9, 2.4), atol=0.06)
        np.testing.assert_allclose(table[[0, 4], 0], (2.6, 1.5), atol=0.06)

    def test_best_of_many(self):
        rng = np.random.default_rng(1)
        self.assertAlmostEqual(bv.winner_error(10, 10, rng), 0.65, delta=0.01)
        self.assertAlmostEqual(bv.winner_error(100, 10, rng), 0.48, delta=0.01)
        self.assertAlmostEqual(bv.winner_error(100, 160, rng), 0.86, delta=0.01)

    def test_early_stopping_and_ensemble(self):
        validation = mlp.fit_lift_curve()["history"]["val"]
        self.assertAlmostEqual(np.argmin(validation) + 1, 482, delta=3)
        alpha, cl, _, _ = mlp.make_dataset()
        query = np.array([[5.0], [-25.0]])
        members = [
            mlp.network_model(mlp.scale_alpha(alpha), cl[:, 0], s)(
                mlp.scale_alpha(query)
            )
            for s in range(5)
        ]
        mean, spread = np.mean(members, axis=0), np.std(members, axis=0)
        truth = mlp.lift_coefficient(query[:, 0])
        np.testing.assert_allclose(mean, (0.526, -1.45), atol=5e-3)
        np.testing.assert_allclose(spread, (0.003, 0.14), atol=(5e-3))
        np.testing.assert_allclose(truth, (0.547, -2.74), atol=2e-3)
        self.assertAlmostEqual((mean[1] - truth[1]) / spread[1], 9, delta=0.5)
        self.assertAlmostEqual(spread[1] / spread[0], 50, delta=5)

    def test_convex_hull(self):
        from scipy.optimize import linprog

        for d, share in ((2, 0.95), (4, 0.60), (6, 0.20), (10, 0.015)):
            rng = np.random.default_rng(d)
            points = rng.random((200, d))
            matrix = np.vstack([points.T, np.ones(200)])
            inside = [
                linprog(np.zeros(200), A_eq=matrix, b_eq=np.append(q, 1)).status == 0
                for q in rng.random((200, d))
            ]
            self.assertAlmostEqual(np.mean(inside), share, delta=0.07)

    def test_exercises(self):
        y = np.array([0.285, 0.312, 0.298, 0.341, 0.276])
        error = np.array([0.290, 0.305, 0.301, 0.322, 0.281]) - y
        self.assertAlmostEqual(rms(error), 0.0097, places=4)
        spread = np.sum((y - y.mean()) ** 2)
        self.assertAlmostEqual(spread, 0.002601, places=6)
        self.assertAlmostEqual(1 - np.sum(error**2) / spread, 0.82, places=2)
        self.assertAlmostEqual(0.2 * np.sqrt(0.6), 0.155, places=3)
        self.assertAlmostEqual(0.2 * np.sqrt(1.4), 0.237, places=3)
        q = 0.21 / 2.21
        self.assertAlmostEqual((1 + q) / (1 - q), 1.21)
        self.assertEqual(np.ceil(8 / q), 85)
        ratio = np.prod(np.arange(36, 40)) / np.prod(np.arange(196.0, 200))
        self.assertAlmostEqual(ratio, 0.0013, places=4)
        inverse = np.linalg.inv([[1, 0.8], [0.8, 1]])
        for x, d2 in (((1.5, 1), 2.4), ((1.5, -1), 15.7)):
            self.assertAlmostEqual(x @ inverse @ np.array(x), d2, delta=0.05)


if __name__ == "__main__":
    unittest.main()
