"""Every number quoted in the note POD for N Points."""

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


FIELD = np.array([[1.0, 0, -1], [0, 1, -1], [-1, 1, 0], [2, -1, -1]])


class HandExampleTests(unittest.TestCase):
    def test_covariance_and_modes(self):
        c = FIELD @ FIELD.T / 2
        expected = [
            [1, 0.5, -0.5, 1.5],
            [0.5, 1, 0.5, 0],
            [-0.5, 0.5, 1, -1.5],
            [1.5, 0, -1.5, 3],
        ]
        np.testing.assert_allclose(c, expected)
        one, two = np.array([1, 0, -1, 2]) / 6**0.5, np.array([1, 2, 1, 0]) / 6**0.5
        np.testing.assert_allclose(c @ one, 4.5 * one)
        np.testing.assert_allclose(c @ two, 1.5 * two, atol=1e-15)
        np.testing.assert_allclose(one @ FIELD, np.array([6, -3, -3]) / 6**0.5)
        np.testing.assert_allclose(
            two @ FIELD, np.array([0, 3, -3]) / 6**0.5, atol=1e-15
        )
        rest = FIELD - np.outer(one, one @ FIELD)
        self.assertAlmostEqual(np.sum(rest**2), 3)
        self.assertEqual(np.sum(FIELD**2), 12)

    def test_split_cell(self):
        u = np.array([[1.0, 1], [1, 1], [2, -2]])
        np.testing.assert_allclose(np.linalg.eigvalsh(u @ u.T), [0, 4, 8], atol=1e-12)
        scaled = np.sqrt([0.5, 0.5, 1])[:, None] * u
        np.testing.assert_allclose(
            np.linalg.eigvalsh(scaled @ scaled.T), [0, 2, 8], atol=1e-12
        )


class ScriptTests(unittest.TestCase):
    def test_three_structures(self):
        s = load("plots/pod_modes_and_temporal_coefficients")
        share = s.pod(s.generate_field()[3])[2]
        np.testing.assert_allclose(100 * share[:3], [68.7, 24.7, 6.3], atol=0.05)

    def test_correlated_signals_mix_the_modes(self):
        s = load("algorithms/pod")
        data, x, y, t = s.generate_synthetic_data(s.N_SAMPLES, s.N_X, s.N_Y)
        pod = s.compute_pod(s.create_snapshot_matrix(data))
        signals = np.array([np.sin(0.5 * t), np.cos(2 * t), np.sin(4 * t)])
        correlation = np.abs(np.corrcoef(signals) - np.eye(3)).max()
        self.assertAlmostEqual(correlation, 0.14, places=2)
        gx, gy = np.meshgrid(x, y, indexing="ij")
        shapes = np.array(
            [
                np.sin(0.02 * gx) * np.cos(0.05 * gy),
                np.cos(0.04 * gx) * np.sin(0.1 * gy),
                np.sin(0.06 * gx) * np.cos(0.15 * gy),
            ]
        ).reshape(3, -1)
        shapes /= np.linalg.norm(shapes, axis=1)[:, None]
        contents = np.abs(shapes @ pod.modes[:, :3])
        mixing = np.sort(contents, axis=0)
        self.assertGreater(mixing[2].min(), 0.98)
        np.testing.assert_allclose(mixing[:2], 0.10, atol=0.02)

    def test_mesh_weighting(self):
        s = load("plots/pod_energy_and_truncation")
        shares = 100 * s.leading_pair_shares(s.DT * np.arange(s.N_SNAPSHOTS))
        np.testing.assert_allclose(shares[:, 0], 80.7, atol=0.06)
        self.assertAlmostEqual(shares[0, 1], 80.7, delta=0.06)
        self.assertAlmostEqual(shares[-1, 1], 88.6, places=1)


class ExerciseTests(unittest.TestCase):
    def test_storage(self):
        self.assertEqual(129 * 45, 5805)
        self.assertAlmostEqual(5805**2 * 8 / 1e6, 270, delta=1)
        self.assertAlmostEqual(11610**2 * 8 / 1e9, 1.08, places=2)
        self.assertAlmostEqual(3580**2 * 8 / 1e6, 103, delta=0.6)

    def test_units(self):
        self.assertEqual(4 / 5, 0.8)
        self.assertGreater(4e6 / (1 + 4e6), 0.999999 - 1e-6)
        scaled = 2000 / 408
        self.assertAlmostEqual(scaled, 4.90, places=2)
        self.assertAlmostEqual(scaled**2, 24.0, places=1)
        self.assertAlmostEqual(scaled**2 / (1 + scaled**2), 0.96, places=3)


if __name__ == "__main__":
    unittest.main()
