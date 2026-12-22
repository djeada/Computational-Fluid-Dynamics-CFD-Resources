"""The averaging examples and every number quoted in the Reynolds-decomposition note."""

import importlib.util
import unittest
from math import pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    spec = importlib.util.spec_from_file_location(path.replace("/", "_"), ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


signal = load("plots/turbulent_flow/main.py")
field = load("plots/time_averaged_velocity_field/main.py")
magnitude = load("plots/mean_velocity_magnitude/main.py")


class FieldTests(unittest.TestCase):
    def test_field_is_homogeneous_in_x(self):
        # Averaging over x is only a Reynolds average if the mean does not vary with x.
        X, Y = field.make_grid()
        clean = field.synthetic_velocity_field(X, Y, np.random.default_rng(0), 0.0)
        mean = field.streamwise_average(clean)
        np.testing.assert_allclose(clean - mean[:, None], 0, atol=1e-12)
        np.testing.assert_allclose(mean, field.mean_profile(Y[:, 0]), atol=1e-12)

    def test_error_of_the_average(self):
        X, Y = field.make_grid()
        y = Y[:, 0]
        errors = []
        for seed in range(60):
            u = field.synthetic_velocity_field(X, Y, np.random.default_rng(seed))
            errors.append(field.streamwise_average(u) - field.mean_profile(y))
        measured = np.sqrt(np.mean(np.square(errors), axis=0))[10:].mean()
        self.assertAlmostEqual(field.average_error(60.0), 0.23, places=2)
        self.assertAlmostEqual(measured, 0.23, delta=0.02)

    def test_noise_has_unit_variance_and_the_stated_length_scale(self):
        dx = 0.75
        noise = field.smooth_noise((2000, 400), dx, 1.0, np.random.default_rng(1))
        self.assertAlmostEqual(noise.var(), 1.0, delta=0.03)
        rho = [np.mean(noise[:, : 400 - k] * noise[:, k:]) for k in range(30)]
        self.assertAlmostEqual(np.trapezoid(rho, dx=dx), field.LENGTH_SCALE, delta=0.2)

    def test_mock_validation_profiles(self):
        _, exp, cfd = magnitude.generate_data()
        self.assertAlmostEqual(np.sqrt(np.mean((cfd - exp) ** 2)), 0.046, places=3)
        self.assertAlmostEqual(exp.max(), 1.5, delta=0.02)
        self.assertAlmostEqual(exp.min(), 0.35, delta=0.01)


class NoteNumberTests(unittest.TestCase):
    def test_signal(self):
        _, u, v = signal.synthetic_signal()
        mean, du = signal.reynolds_decomposition(u)
        self.assertAlmostEqual(mean, 12.23, places=2)
        self.assertAlmostEqual(du.mean(), 0, places=12)
        self.assertAlmostEqual(np.mean(du * (v - v.mean()) < 0), 0.61, places=2)

    def test_window_average(self):
        omega, T = 2 * pi * 5, 1.0
        self.assertAlmostEqual(2 / (omega * T), 0.064, places=3)

    def test_channel_anisotropy(self):
        uu, vv, ww = 7.6684, 0.31974, 1.4997  # DNS of Moser et al., y+ = 15.9
        total = uu + vv + ww
        self.assertAlmostEqual(uu / total, 0.81, places=2)
        self.assertAlmostEqual(uu / total - 1 / 3, 0.47, delta=6e-3)

    def test_eight_samples(self):
        u = np.array([10.8, 9.1, 11.6, 8.7, 10.3, 9.5, 11.2, 8.8])
        v = np.array([-0.2, 0.5, -0.6, 0.1, 0.4, -0.3, 0.2, -0.1])
        mean, du = signal.reynolds_decomposition(u)
        uu, vv, uv = np.mean(du**2), np.mean(v**2), np.mean(du * v)
        self.assertAlmostEqual(mean, 10.0)
        self.assertAlmostEqual(v.sum(), 0)
        np.testing.assert_allclose([uu, vv, uv], [1.115, 0.12, -0.134], atol=5e-4)
        self.assertAlmostEqual(uv / sqrt(uu * vv), -0.37, places=2)
        self.assertAlmostEqual(-1.2 * uv, 0.16, places=2)
        k = (uu + 2 * vv) / 2
        self.assertAlmostEqual(k, 0.678, delta=6e-4)
        self.assertAlmostEqual(sqrt(uu) / mean, 0.106, places=3)
        self.assertAlmostEqual(sqrt(2 * k / 3) / mean, 0.067, places=3)
        self.assertAlmostEqual(-1.2 * uv / (1.8e-5 * 100), 90, delta=2)

    def test_exercises(self):
        self.assertAlmostEqual(sqrt(1.2), 1.10, places=2)
        self.assertAlmostEqual(sqrt(1.2 - 1.012), 0.43, places=2)
        self.assertAlmostEqual(sqrt(1.2 + 1.012), 1.49, places=2)
        # Mean speed for Gaussian cross-stream fluctuations, by quadrature.
        x, weight = np.polynomial.hermite_e.hermegauss(40)
        weight = weight / weight.sum()
        V, W = np.meshgrid(4 * x, 4 * x)
        speed = np.sqrt(400 + V**2 + W**2) @ weight @ weight
        self.assertAlmostEqual(speed, 20.8, delta=0.06)
        rho, u = np.array([1.2, 0.4]), np.array([10.0, 20.0])
        favre = np.mean(rho * u) / rho.mean()
        flux = np.mean((rho - rho.mean()) * (u - u.mean()))
        self.assertAlmostEqual(favre, 12.5)
        self.assertAlmostEqual(flux, -2.0)
        self.assertAlmostEqual(np.mean(u - favre), -flux / rho.mean())


if __name__ == "__main__":
    unittest.main()
