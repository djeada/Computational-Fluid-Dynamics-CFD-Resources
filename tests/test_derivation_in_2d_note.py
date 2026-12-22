"""Every number quoted in the note on two-point POD."""

import importlib.util
import sys
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    """Import a script once per process, so that long simulations are shared."""
    key = "note_" + name.replace("/", "_")
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, SCRIPTS / name / "main.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]


two = load("plots/longitudinal_velocity_fluctuations_and_projections")
eig = load("plots/eigenvector_projection")


class TwoPointTests(unittest.TestCase):
    def setUp(self):
        self.data = two.generate_fluctuations()[1]
        self.cov = two.covariance(self.data)

    def test_covariance(self):
        np.testing.assert_allclose(
            self.cov, [[5.074, 2.991], [2.991, 5.195]], atol=6e-4
        )
        rho = self.cov[0, 1] / np.sqrt(self.cov[0, 0] * self.cov[1, 1])
        self.assertAlmostEqual(rho, 0.583, places=3)
        self.assertAlmostEqual(np.trace(self.cov) / 2, 5.134, places=3)
        self.assertAlmostEqual(two.PHI @ self.cov @ two.PHI, 7.49, places=2)
        self.assertAlmostEqual(4 * 5.074 + 4 * 2.991 + 5.195, 37.455, places=6)

    def test_modes(self):
        values, vectors = np.linalg.eigh(self.cov)
        np.testing.assert_allclose(values[::-1], [8.126, 2.143], atol=6e-4)
        phi = np.abs(vectors[:, 1])
        np.testing.assert_allclose(phi, [0.700, 0.714], atol=6e-4)
        self.assertAlmostEqual(np.degrees(np.arctan2(phi[1], phi[0])), 45.6, places=1)
        self.assertAlmostEqual(values[1] / values.sum(), 0.791, places=3)

    def test_model_covariance(self):
        values = np.linalg.eigvalsh([[5.0, 2.8], [2.8, 5.0]])
        np.testing.assert_allclose(values, [2.2, 7.8])

    def test_gain_error_turns_the_modes(self):
        _, values, vectors = eig.principal_directions(self.data * [[1.0], [3.0]])
        phi = np.abs(vectors[:, 0])
        self.assertAlmostEqual(np.degrees(np.arctan2(phi[1], phi[0])), 78.4, places=1)
        self.assertAlmostEqual(values[0] / values.sum(), 0.938, places=3)

    def test_sine_signals(self):
        s = load("plots/pod_modes_2d")
        share = s.pod_contributions(s.generate_signals()[1])[2]
        self.assertAlmostEqual(100 * share[0], 79.9, places=1)
        np.testing.assert_allclose(
            np.linalg.eigvalsh([[0.625, 0.375], [0.375, 0.625]]), [0.25, 1.0]
        )


class ExerciseTests(unittest.TestCase):
    def test_closed_form(self):
        c = np.array([[5.074, 2.991], [2.991, 5.195]])
        self.assertAlmostEqual((5.074 + 2 * 2.991 + 5.195) / 2, 8.1255)
        self.assertAlmostEqual((5.074 - 2 * 2.991 + 5.195) / 2, 2.1435)
        self.assertAlmostEqual(np.hypot(0.0605, 2.991), 2.9916, places=4)
        np.testing.assert_allclose(np.linalg.eigvalsh(c), [2.1429, 8.1261], atol=6e-5)
        two_theta = np.degrees(np.arctan2(5.982, -0.121))
        self.assertAlmostEqual(two_theta, 91.16, places=2)

    def test_four_samples(self):
        u = np.array([[1.0, 2, -1, -2], [2, 1, -2, -1]])
        np.testing.assert_allclose(np.linalg.eigvalsh(u @ u.T / 3), [2 / 3, 6])
        phi = np.ones(2) / np.sqrt(2)
        rest = u - np.outer(phi, phi @ u)
        np.testing.assert_allclose(np.abs(rest), 0.5)
        self.assertAlmostEqual(np.sum(rest**2), 2)

    def test_trial_direction(self):
        phi = np.array([2.0, 1.0]) / np.sqrt(5)
        value = phi @ np.array([[5.0, 2.8], [2.8, 5.0]]) @ phi
        self.assertAlmostEqual(value, 7.24)


if __name__ == "__main__":
    unittest.main()
