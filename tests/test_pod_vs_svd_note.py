"""Every number quoted in the note on POD and the SVD."""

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


U = np.array([[1.0, 1, -2], [1, -1, 0]])
pod_script = load("algorithms/pod")


class HandExampleTests(unittest.TestCase):
    def test_both_routes(self):
        np.testing.assert_allclose(U @ U.T, [[6, 0], [0, 2]])
        k = U.T @ U / 2
        np.testing.assert_allclose(k, [[1, 0, -1], [0, 1, -1], [-1, -1, 2]])
        np.testing.assert_allclose(k @ [1, 1, -2], [3, 3, -6])
        np.testing.assert_allclose(k @ [1, -1, 0], [1, -1, 0])
        np.testing.assert_allclose(
            np.linalg.svd(U, compute_uv=False), [2.449, 1.414], atol=6e-4
        )


class AccuracyTests(unittest.TestCase):
    def setUp(self):
        self.exact = 10.0 ** np.linspace(0, -16, 33)
        self.matrix = pod_script.matrix_with_spectrum(self.exact)

    def test_floors(self):
        direct, left, snapshot, modes = pod_script.singular_values_by_route(self.matrix)
        np.testing.assert_allclose(direct[:28], self.exact[:28], rtol=0.02)
        self.assertGreater(snapshot[-1], 1e-10)
        self.assertLess(snapshot[-1], 1e-7)
        self.assertLess(pod_script.overlap(left).max(), 1e-13)
        self.assertGreater(pod_script.overlap(modes)[-1], 0.1)

    def test_single_precision_floor(self):
        self.assertAlmostEqual(np.sqrt(np.finfo(np.float32).eps), 3e-4, delta=1e-4)
        self.assertAlmostEqual(np.sqrt(np.finfo(float).eps), 1.5e-8, delta=1e-9)


class ImageTests(unittest.TestCase):
    def test_ranks(self):
        s = load("algorithms/image_compression_using_svd")
        ratios = s.energy_ratios(
            np.linalg.svd(s.load_grayscale_image(), compute_uv=False)
        )
        self.assertEqual(s.rank_for_energy(ratios, 0.95), 3)
        self.assertEqual(s.rank_for_energy(ratios, 0.99), 21)
        self.assertEqual(512**2, 262144)
        self.assertEqual(25 * 1025, 25625)


class WakeTests(unittest.TestCase):
    def test_randomized_svd(self):
        wake = load("algorithms/cylinder_wake_modes")
        data = wake.simulate()
        x = data.velocity[:, -wake.N_CYCLE :]
        self.assertEqual(x.shape, (14016, 98))
        y = np.sqrt(data.double_weights)[:, None] * (x - x.mean(1, keepdims=True))
        exact = np.linalg.svd(y, compute_uv=False)[:8]
        rng = np.random.default_rng(0)
        q = np.linalg.qr(y @ rng.standard_normal((98, 16)))[0]
        for tolerance in (1e-2, 1e-5):
            found = np.linalg.svd(q.T @ y, compute_uv=False)[:8]
            self.assertLess(np.abs(found / exact - 1).max(), tolerance)
            q = np.linalg.qr(y @ (y.T @ q))[0]


class ExerciseTests(unittest.TestCase):
    def test_storage(self):
        self.assertEqual(14016 * 98, 1373568)
        total = 4 * (14016 + 98 + 1) + 14016
        self.assertEqual(total, 70476)
        self.assertAlmostEqual(1373568 / total, 19.5, places=1)

    def test_small_singular_value(self):
        for third, visible in ((1e-6, True), (1e-9, False)):
            values = np.array([1, 1e-4, third])
            direct, _, snapshot, _ = pod_script.singular_values_by_route(
                pod_script.matrix_with_spectrum(values)
            )
            self.assertAlmostEqual(direct[2] / third, 1, delta=0.01)
            self.assertEqual(abs(snapshot[2] / third - 1) < 0.01, visible)


if __name__ == "__main__":
    unittest.main()
