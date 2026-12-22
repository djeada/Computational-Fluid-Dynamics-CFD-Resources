"""Every number quoted in notes/machine_learning/neural_networks/neural_operators.md."""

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


fno = load("algorithms/fourier_neural_operator_1d")


class NeuralOperatorsNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.study = fno.burgers_study()

    def test_four_points(self):
        x = np.arange(4) / 4
        f = 1 + np.sin(2 * np.pi * x)
        np.testing.assert_allclose(f, (1, 2, 1, 0), atol=1e-12)
        m = fno.exact_multiplier(np.array([0, 1, 4, 16]))
        np.testing.assert_allclose(m[:3], (1, 0.717, 0.137), atol=5e-4)
        self.assertAlmostEqual(m[3], 0.0098, places=4)
        u = np.fft.irfft(np.fft.rfft(f) * np.append(m[:2], 0), n=4)
        np.testing.assert_allclose(u, (1, 1.717, 1, 0.283), atol=5e-4)
        self.assertAlmostEqual(1 + m[1] * np.sin(np.pi / 4), 1.507, places=3)

    def test_linear_layer(self):
        rng = np.random.default_rng(fno.SEED)
        forcing, solution = fno.make_training_set(rng)
        test = fno.random_coefficients(rng, 1, fno.K_TEST_MAX)
        for n_modes, error, factor in ((4, 8.5e-2, 1e-4), (31, 3.4e-4, 0.1)):
            weights = fno.fit_spectral_weights(forcing, solution, n_modes)
            errors = fno.zero_shot_errors(weights, test)
            np.testing.assert_allclose(errors, error, rtol=0.02)
            exact = fno.exact_multiplier(np.arange(n_modes + 1))
            worst = np.max(np.abs(weights - exact) / exact)
            self.assertAlmostEqual(worst / factor, 1, delta=0.1)

    def test_burgers(self):
        for error in self.study["grids"].values():
            self.assertAlmostEqual(error, 0.032, places=3)
        curves = self.study["amplitude"]
        network = curves["Fourier neural operator"]
        self.assertAlmostEqual(curves["one linear layer"][2], 0.53, places=2)
        self.assertAlmostEqual(network[4], 0.15, places=2)
        self.assertAlmostEqual(network[5], 0.29, places=2)
        self.assertLess(max(curves["solver on 64 points"]), 0.02)

    def test_coarse_solver_and_mean(self):
        fine, truth = fno.burgers_pairs(self.study["test"], 256)
        for n, error in ((16, 0.15), (32, 0.030)):
            step = 256 // n
            coarse = fno.solve_burgers(fine[:, ::step])
            value = fno.mean_relative_error(coarse, truth[:, ::step])
            self.assertAlmostEqual(value, error, delta=5e-3)
        output = fno.fno_forward(self.study["params"], fine)[0]
        self.assertAlmostEqual(np.abs(output.mean(axis=1)).max(), 0.009, places=3)

    def test_fewer_samples(self):
        first, last = fno.burgers_pairs(self.study["test"], 64)
        coef = fno.burgers_initial(np.random.default_rng(1), 50)
        params = fno.train_fno(*fno.burgers_pairs(coef, 64), epochs=1200)
        error = fno.mean_relative_error(fno.fno_forward(params, first)[0], last)
        self.assertAlmostEqual(error, 0.086, delta=2e-3)

    def test_fixed_shapes(self):
        curves = fno.basis_errors(range(60)).values()
        needed = [int(np.argmax(curve < 0.01)) for curve in curves]
        self.assertEqual(needed, [4, 12, 35])

    def test_solver_against_series(self):
        # Weak waves follow the heat equation, and the mean is conserved.
        x = np.arange(64) / 64
        u = 1e-6 * np.sin(2 * np.pi * x)
        decay = np.exp(-fno.BURGERS_NU * (2 * np.pi) ** 2 * fno.BURGERS_TIME)
        np.testing.assert_allclose(fno.solve_burgers(u[None])[0], decay * u, atol=1e-11)

    def test_exercises(self):
        self.assertEqual(16 * 32 * 32, 16_384)
        self.assertEqual(32 * 32 + 32, 1056)
        self.assertEqual((64 * 6, 4096 * 12), (384, 49_152))
        self.assertAlmostEqual(4096 / 12, 341, delta=0.5)

    def test_gradient(self):
        """The hand-written gradient of the operator against central differences."""
        rng = np.random.default_rng(5)
        params = fno.init_fno(rng, width=3, n_modes=4, n_layers=2)
        u0, target = rng.normal(size=(2, 2, 16))

        def loss(p):
            return fno.fno_loss(fno.fno_forward(p, u0)[0], target)[0]

        output, cache = fno.fno_forward(params, u0)
        grads = fno.fno_gradient(params, cache, fno.fno_loss(output, target)[1])
        for i, (p, grad) in enumerate(zip(params, grads)):
            directions = (1, 1j) if np.iscomplexobj(p) else (1,)
            for index in np.ndindex(p.shape):
                for part in directions:
                    values = []
                    for h in (1e-6, -1e-6):
                        moved = [q.copy() for q in params]
                        moved[i][index] += h * part
                        values.append(loss(moved))
                    numeric = (values[0] - values[1]) / 2e-6
                    exact = grad[index].real if part == 1 else grad[index].imag
                    self.assertAlmostEqual(numeric, exact, places=7)


if __name__ == "__main__":
    unittest.main()
