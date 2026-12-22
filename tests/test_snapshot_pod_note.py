"""Every number quoted in the note on the method of snapshots."""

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


script = load("algorithms/snapshot_pod")
FIELD = np.array([[2.0, 1, -2], [-2, 1, 2], [0, -2, 0]]).T


class HandExampleTests(unittest.TestCase):
    def test_three_snapshots(self):
        k = FIELD.T @ FIELD / 2
        np.testing.assert_allclose(k, [[4.5, -3.5, -1], [-3.5, 4.5, -1], [-1, -1, 2]])
        np.testing.assert_allclose(np.linalg.eigvalsh(k), [0, 3, 8], atol=1e-14)
        image = FIELD @ np.array([1, -1, 0]) / 2**0.5
        np.testing.assert_allclose(image, np.array([4, 0, -4]) / 2**0.5)
        self.assertAlmostEqual(np.linalg.norm(image), 4)
        self.assertAlmostEqual(8 / 11, 0.73, places=2)


class ScriptTests(unittest.TestCase):
    def test_shares(self):
        data = script.generate_synthetic_data(script.N_SAMPLES, script.N_X, script.N_Y)
        pod = script.compute_pod(script.create_snapshot_matrix(data[0]), "snapshot")
        np.testing.assert_allclose(
            100 * pod.energy_fractions[:3], [49.1, 39.2, 11.7], atol=0.05
        )

    def test_record_length(self):
        for length, share in ((0.25, 95.9), (0.5, 84.1), (1, 50)):
            self.assertAlmostEqual(
                100 * script.first_mode_share(length), share, delta=0.06
            )
        longer = [script.first_mode_share(s) for s in np.linspace(1, 4, 61)]
        self.assertLess(max(longer), 0.56)

    def test_clustered_snapshots(self):
        phases, duration = script.clustered_phases()
        waves = script.wave_snapshots(phases)
        equal = script.weighted_snapshot_energies(waves, np.ones(len(phases)))
        timed = script.weighted_snapshot_energies(waves, duration)
        np.testing.assert_allclose(equal[:2], [0.67, 0.33], atol=0.005)
        np.testing.assert_allclose(timed[:2], 0.5, atol=1e-3)

    def test_wake_period(self):
        wake = load("algorithms/cylinder_wake_modes")
        data = wake.simulate()
        cycle = slice(-wake.N_CYCLE, None)
        st = wake.shedding_frequency(data.times[cycle], data.lift[cycle])
        self.assertAlmostEqual(1 / st, 6.12, places=2)


class ExerciseTests(unittest.TestCase):
    def test_costs(self):
        self.assertEqual(1e6 * 500**2 / 500**3, 2000)
        self.assertEqual(1e7**2 * 8, 8e14)
        self.assertAlmostEqual((5805 / 3580) ** 2, 2.63, places=2)

    def test_two_snapshots(self):
        u = np.array([[2.0, 1], [1, 2], [0, 1]])
        values, v = np.linalg.eigh(u.T @ u)
        np.testing.assert_allclose(values, [1.4689, 9.5311], atol=6e-5)
        v1 = np.abs(v[:, 1])
        np.testing.assert_allclose(v1, [0.6618, 0.7497], atol=6e-5)
        np.testing.assert_allclose(u @ v1, [2.0733, 2.1612, 0.7497], atol=6e-5)
        phi = u @ v1 / np.sqrt(values[1])
        np.testing.assert_allclose(phi, [0.6716, 0.7000, 0.2428], atol=6e-5)
        np.testing.assert_allclose(phi @ u, [2.0432, 2.3145], atol=2e-4)
        v2 = np.array([-v1[1], v1[0]])
        np.testing.assert_allclose(u @ v2, [-0.8376, 0.5739, 0.6618], atol=6e-5)
        np.testing.assert_allclose(
            u @ v2 / np.sqrt(values[0]), [-0.6911, 0.4735, 0.5461], atol=6e-5
        )
        np.testing.assert_allclose(np.sqrt(values), [1.2120, 3.0873], atol=6e-5)


if __name__ == "__main__":
    unittest.main()
