"""Every number quoted in the note Proper Orthogonal Decomposition."""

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


FLUCTUATIONS = np.array([[2.0, 1, -2], [-2, 1, 2], [0, -2, 0]]).T


class HandExampleTests(unittest.TestCase):
    def test_candidates(self):
        fields = np.array([[7.0, 6, 3], [3, 6, 7], [5, 3, 5]]).T
        np.testing.assert_allclose(fields.mean(axis=1), 5)
        np.testing.assert_allclose(fields - 5, FLUCTUATIONS)
        self.assertEqual(np.sum(FLUCTUATIONS**2), 22)
        for pattern, energy in (
            ((1, 1, 1), 2),
            ((0, 1, 0), 6),
            ((1, 0, 0), 8),
            ((1, 0, -1), 16),
        ):
            phi = np.array(pattern) / np.linalg.norm(pattern)
            self.assertAlmostEqual(np.sum((phi @ FLUCTUATIONS) ** 2), energy)
        self.assertAlmostEqual(np.linalg.svd(FLUCTUATIONS)[1][0] ** 2, 16)
        self.assertAlmostEqual(np.sqrt(6 / 22), 0.52, places=2)


class WakeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.wake = load("algorithms/cylinder_wake_modes")
        cls.data = cls.wake.simulate()
        cls.cycle = slice(-cls.wake.N_CYCLE, None)
        cls.pod = cls.wake.weighted_pod(
            cls.data.velocity[:, cls.cycle], cls.data.double_weights
        )

    def test_size_and_strouhal(self):
        self.assertEqual(self.data.velocity.shape[0], 14016)
        self.assertEqual(self.wake.N_CYCLE, 98)
        st = self.wake.shedding_frequency(
            self.data.times[self.cycle], self.data.lift[self.cycle]
        )
        self.assertAlmostEqual(st, 0.163, places=3)
        self.assertAlmostEqual(-3.3265 / 100 + 0.1816 + 1.6e-2, 0.164, places=3)

    def test_energies_and_errors(self):
        e = 100 * self.pod.energy_fractions
        np.testing.assert_allclose(e[:6], [48.6, 46.9, 2.0, 2.0, 0.2, 0.2], atol=0.05)
        captured = np.cumsum(self.pod.energy_fractions)
        self.assertAlmostEqual(100 * captured[1], 95.5, places=1)
        self.assertAlmostEqual(100 * captured[3], 99.5, places=1)
        rms = 100 * np.sqrt(1 - captured)
        self.assertAlmostEqual(rms[1], 21, delta=0.5)
        self.assertAlmostEqual(rms[3], 6.8, places=1)
        self.assertAlmostEqual(rms[7], 0.8, places=1)

    def test_steady_flow_is_missed(self):
        w = self.data.double_weights
        gap = self.data.steady - self.pod.mean[:, 0]
        modes = self.pod.modes[:, :8]
        rest = gap - modes @ (modes.T @ (w * gap))
        self.assertGreater(np.sqrt(np.sum(w * rest**2) / np.sum(w * gap**2)), 0.9999)


class SyntheticTests(unittest.TestCase):
    def test_truncation(self):
        s = load("plots/pod_energy_and_truncation")
        x, y = s.stretched_mesh()
        data = s.wake_snapshots(x, y, s.DT * np.arange(s.N_SNAPSHOTS))
        pod = s.weighted_pod(data, s.area_weights(x, y))
        self.assertEqual(s.modes_for_energy(pod.energy_fractions, 0.9), 4)
        self.assertEqual(s.modes_for_energy(pod.energy_fractions, 0.99), 26)

    def test_mean_left_in(self):
        s = load("plots/pod_analysis_for_flow_fields")
        data = s.generate_snapshots()
        values = s.pod(data)[0]
        shares = 100 * values / values.sum()
        np.testing.assert_allclose(shares[:2], [34, 33], atol=0.6)
        self.assertAlmostEqual(100 * s.raw_energy_fractions(data)[0], 57, delta=0.5)
        self.assertAlmostEqual(100 - shares[:6].sum(), 10, delta=0.6)
        self.assertAlmostEqual(100 * np.sqrt(1 - shares[:6].sum() / 100), 31, delta=1)


class ExerciseTests(unittest.TestCase):
    def test_eigenvalue_list(self):
        lam = np.array([12, 6, 1.5, 0.3, 0.15, 0.05])
        np.testing.assert_allclose(
            np.cumsum(lam) / lam.sum(), [0.6, 0.9, 0.975, 0.99, 0.9975, 1]
        )

    def test_travelling_wave(self):
        n, m = 64, 200
        x, t = 2 * np.pi * np.arange(n) / n, 2 * np.pi * np.arange(m) / m
        u = np.cos(x[:, None] - t)
        values = np.linalg.svd(u, compute_uv=False) ** 2 / (m - 1)
        np.testing.assert_allclose(values[:2], 16.08, atol=0.005)
        self.assertLess(values[2], 1e-20)


if __name__ == "__main__":
    unittest.main()
