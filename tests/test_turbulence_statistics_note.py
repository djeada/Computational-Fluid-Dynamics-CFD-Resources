"""The synthetic signal and every number quoted in the turbulence-statistics note."""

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


class SignalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(5)
        cls.noise = signal.correlated_noise((400, 5000), rng)  # 2 s each

    def test_prescribed_statistics(self):
        _, u, v = signal.synthetic_signal(duration=200.0)
        du, dv = u - u.mean(), v - v.mean()
        self.assertAlmostEqual(u.mean(), signal.MEAN_VELOCITY, delta=0.03)
        self.assertAlmostEqual(du.std(), signal.U_RMS, delta=0.02)
        self.assertAlmostEqual(dv.std(), signal.V_RMS, delta=0.01)
        rho = np.mean(du * dv) / (du.std() * dv.std())
        self.assertAlmostEqual(rho, signal.CORRELATION, delta=0.02)

    def test_autocorrelation_is_exponential(self):
        rho = [
            np.mean(self.noise[:, : 5000 - lag] * self.noise[:, lag:])
            for lag in (0, 10, 20, 40)
        ]
        np.testing.assert_allclose(rho, np.exp([0, -0.5, -1, -2]), atol=0.02)

    def test_error_of_the_mean_and_variance(self):
        T = 2.0
        error = signal.U_RMS * self.noise.mean(axis=1).std()
        self.assertAlmostEqual(error / signal.mean_error(T), 1, delta=0.1)
        long = signal.U_RMS * sqrt(2 * signal.TIME_SCALE / T)
        self.assertAlmostEqual(signal.mean_error(T) / long, 1, delta=5e-3)
        relative = np.mean(self.noise**2, axis=1).std()
        self.assertAlmostEqual(relative / sqrt(2 * signal.TIME_SCALE / T), 1, delta=0.1)
        self.assertAlmostEqual(signal.mean_error(0.4), 0.18, places=2)

    def test_spectrum_integrates_to_the_variance(self):
        omega = np.geomspace(1e-3, 1e8, 20001)
        area = np.trapezoid(signal.exact_spectrum(omega) * omega, np.log(omega))
        self.assertAlmostEqual(area, signal.U_RMS**2, places=5)


class NoteNumberTests(unittest.TestCase):
    def test_moments(self):
        s = (np.arange(200000) + 0.5) / 200000
        for values, flatness in ((2 * s - 1, 1.8), (np.sin(2 * pi * s), 1.5)):
            variance = np.mean(values**2)
            self.assertAlmostEqual(np.mean(values**4) / variance**2, flatness, 6)
        self.assertAlmostEqual(sqrt(3), 1.73, places=2)

    def test_hot_wire(self):
        tau, u_rms = 8e-3, 0.9
        ratio = 1.96 * u_rms / 0.06
        T = 2 * tau * ratio**2
        self.assertAlmostEqual(ratio, 29.4, places=6)
        self.assertAlmostEqual(T, 13.8, delta=0.05)
        self.assertAlmostEqual(T / (2 * tau), 864, delta=0.5)
        self.assertAlmostEqual(1e4 * T, 138000, delta=500)
        self.assertAlmostEqual(sqrt(0.016 / 13.8), 0.034, places=3)
        self.assertAlmostEqual(sqrt(2 * tau / signal.TIME_STEP), 6.3, places=1)
        self.assertAlmostEqual(0.2 * 39.2**2, 307, delta=0.5)

    def test_taylor_and_spectrum(self):
        self.assertAlmostEqual(12 * 0.008, 0.096)
        self.assertAlmostEqual(0.9 / 12, 0.075)
        self.assertAlmostEqual(1 / (2 * pi * 8e-3), 20, delta=0.2)
        self.assertAlmostEqual(signal.exact_spectrum(0), 4.1e-3, delta=5e-5)

    def test_exercises(self):
        self.assertAlmostEqual(30 / 0.04, 750)
        self.assertAlmostEqual(1.96 / sqrt(750), 0.072, places=3)
        tau = pi * 4.1e-3 / (2 * 0.81)
        self.assertAlmostEqual(1e3 * tau, 8.0, places=1)
        self.assertAlmostEqual(12e3 * tau, 95, delta=0.5)
        r = np.linspace(0, 60, 600001)
        f, g = np.exp(-r), (1 - r / 2) * np.exp(-r)
        self.assertAlmostEqual(np.trapezoid(g, r) / np.trapezoid(f, r), 0.5, places=6)


if __name__ == "__main__":
    unittest.main()
