"""Every number quoted in notes/machine_learning/fundamentals/neural_networks.md."""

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


mlp = load("algorithms/mlp_regression")


def step(params, x, y, eta=0.1):
    """Output, gradients, and parameters after one step of gradient descent."""
    u = mlp.forward(params, np.array([[x]]))[0][0, 0]
    grads = mlp.hand_gradients(params, x, y)
    new = [(w - eta * gw, b - eta * gb) for (w, b), (gw, gb) in zip(params, grads)]
    return u, grads, new


class NeuralNetworksNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fit = mlp.fit_lift_curve()

    def test_hand_example(self):
        u, grads, new = step(mlp.hand_network(), 0.5, 0.5)
        self.assertAlmostEqual(u, 0.9640, places=4)
        self.assertAlmostEqual((u - 0.5) ** 2 / 2, 0.1077, places=4)
        (gw, gb), (gv, gc) = grads
        np.testing.assert_allclose(gw[0], (0.0164, -0.2320), atol=6e-5)
        np.testing.assert_allclose(gb, (0.0328, -0.4640), atol=6e-5)
        np.testing.assert_allclose(gv[:, 0], (0.4473, 0), atol=6e-5)
        self.assertAlmostEqual(gc[0], 0.4640, places=4)
        (w, b), (v, c) = new
        np.testing.assert_allclose(w[0], (1.998, 2.023), atol=5e-4)
        np.testing.assert_allclose(b, (0.997, -0.954), atol=5e-4)
        np.testing.assert_allclose(v[:, 0], (0.955, -1), atol=5e-4)
        self.assertAlmostEqual(c[0], -0.046, places=3)
        u = step(new, 0.5, 0.5)[0]
        self.assertAlmostEqual(u, 0.816, places=3)
        self.assertAlmostEqual((u - 0.5) ** 2 / 2, 0.050, places=3)

    def test_gradient_check(self):
        central = mlp.gradient_check([1e-2, 1e-3, 1e-5, 1e-12])[1]
        self.assertAlmostEqual(central[0] / central[1], 100, delta=1)
        self.assertLess(central[2], 1e-10)
        self.assertGreater(central[3], 1e-6)

    def test_lift_curve(self):
        count = sum(w.size + b.size for w, b in self.fit["params"])
        self.assertEqual(count, 1153)
        self.assertEqual((2 * 32, 33 * 32, 33), (64, 1056, 33))
        train = np.sqrt(self.fit["history"]["train"])
        validation = np.sqrt(self.fit["history"]["val"])
        self.assertAlmostEqual(train[-1], 0.023, places=3)
        self.assertAlmostEqual(validation[-1], 0.038, places=3)
        self.assertAlmostEqual(np.argmax(train < mlp.NOISE_STD), 500, delta=60)

    def test_spoiled(self):
        runs = mlp.spoiled_trainings()
        final = [history[-1] for history, _ in runs.values()]
        np.testing.assert_allclose(final, (0.0231, 0.146, 0.064, 0.044), atol=6e-4)

    def test_against_classical(self):
        from scipy.interpolate import make_smoothing_spline

        alpha, cl, _, _ = self.fit["data"]
        fine = np.linspace(-10, 25, 401)
        truth = mlp.lift_coefficient(fine)
        order = np.argsort(alpha[:, 0])
        spline = make_smoothing_spline(alpha[order, 0], cl[order, 0])
        network = self.fit["predict"](self.fit["params"], fine[:, None])[:, 0]
        self.assertAlmostEqual(np.sqrt(np.mean((spline(fine) - truth) ** 2)), 0.015, 3)
        self.assertAlmostEqual(np.sqrt(np.mean((network - truth) ** 2)), 0.016, 3)
        x = mlp.scale_alpha(alpha)
        far = mlp.network_model(x, cl[:, 0], 0)(mlp.scale_alpha(np.array([[-25.0]])))
        self.assertGreater(far[0] - mlp.lift_coefficient(-25.0), 1)
        errors = mlp.compare_with_classical(sizes=(30, 240))
        np.testing.assert_allclose(errors["kriging"], (0.090, 0.019), atol=6e-4)
        np.testing.assert_allclose(errors["network"], (0.104, 0.014), atol=6e-4)

    def test_exercises(self):
        self.assertEqual(7 * 64 + 65 * 64 + 65, 4673)
        total = 7 * 128 + 129 * 128 + 129 * 10_000
        self.assertEqual(total, 1_307_408)
        self.assertAlmostEqual(129 * 10_000 / total, 0.99, places=2)
        params = [
            (np.array([[0.5, -1.0]]), np.array([0.0, 0.5])),
            (np.array([[1.0], [2.0]]), np.array([0.0])),
        ]
        u, grads, new = step(params, 1.0, 0.5)
        self.assertAlmostEqual(u, -0.4621, places=4)
        np.testing.assert_allclose(grads[0][1], (-0.7567, -1.5133), atol=6e-5)
        np.testing.assert_allclose(grads[1][0][:, 0], (-0.4446, 0.4446), atol=6e-5)
        before, after = (u - 0.5) ** 2 / 2, (step(new, 1.0, 0.5)[0] - 0.5) ** 2 / 2
        self.assertAlmostEqual(before, 0.4628, places=4)
        self.assertAlmostEqual(after, 0.0174, places=4)
        self.assertAlmostEqual(before / after, 27, delta=0.5)
        from scipy.stats import norm

        self.assertAlmostEqual(2 * norm.sf(2), 0.046, places=3)
        self.assertAlmostEqual(2 * norm.sf(0.25), 0.80, places=2)
        u, grads, _ = step(mlp.hand_network(), 3.0, 0.5)
        self.assertAlmostEqual(u, 8.9e-5, delta=1e-6)
        np.testing.assert_allclose(grads[0][0][0], (-5.0e-6, 2.7e-4), rtol=0.02)


if __name__ == "__main__":
    unittest.main()
