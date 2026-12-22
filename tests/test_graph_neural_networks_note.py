"""Every number quoted in notes/machine_learning/neural_networks/graph_neural_networks.md."""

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


gnn = load("plots/gnn_message_passing")


def layer(h, w, to_right=1.0):
    """Messages on a row of nodes; to_right scales what arrives at the right end."""
    h = np.array(h, float)
    message = w * (h[:-1] - h[1:])
    new = h.copy()
    new[:-1] -= message
    new[1:] += to_right * message
    return new


class GraphNetworksNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mesh = gnn.cylinder_mesh()
        points, triangles = cls.mesh
        cls.edges = gnn.unique_edges(triangles)
        cls.source = int(np.argmin(np.hypot(*(points - np.array(gnn.SOURCE_POINT)).T)))
        cls.hops = gnn.hop_distances(len(points), cls.edges, cls.source)

    def test_four_nodes(self):
        one = layer((8, 0, 0, 0), 0.25)
        two = layer(one, 0.25)
        np.testing.assert_allclose(one, (6, 2, 0, 0))
        np.testing.assert_allclose(two, (5, 2.5, 0.5, 0))
        np.testing.assert_allclose(layer(two, 0.25), (4.375, 2.625, 0.875, 0.125))
        np.testing.assert_allclose(layer((8, 0, 0, 0), 0.25, 1.1), (6, 2.2, 0, 0))

    def test_learning(self):
        def loss(w):
            return 0.5 * np.sum((layer((8, 0, 0, 0), w) - (5, 3, 0, 0)) ** 2)

        for w in (0.25, 0.375, 0.5):
            slope = (loss(w + 1e-5) - loss(w - 1e-5)) / 2e-5
            self.assertAlmostEqual(slope, 128 * w - 48, places=5)
        self.assertAlmostEqual(0.25 + 0.005 * 16, 0.33)

    def test_reach(self):
        points = self.mesh[0]
        self.assertEqual(len(points), 1326)
        self.assertEqual(self.hops.max(), 35)
        near = self.hops <= 8
        self.assertEqual(near.sum(), 148)
        distance = np.hypot(*(points[near] - points[self.source]).T).max()
        self.assertLess(distance, 0.85 * 2 * gnn.RADIUS)

    def test_diffusion_and_conservation(self):
        _, history, _, drift = gnn.run_diffusion(*self.mesh)
        self.assertEqual(len(history["t"]) - 1, 438)
        self.assertLess(abs(drift), 1e-14)
        _, total, error = gnn.rollout_with_errors(*self.mesh, conservative=False)
        self.assertAlmostEqual(total[-1], 1.013, places=3)
        self.assertAlmostEqual(error[-1], 0.020, places=3)
        _, total, error = gnn.rollout_with_errors(*self.mesh, conservative=True)
        self.assertLess(np.abs(total - 1).max(), 1e-12)
        self.assertAlmostEqual(error[-1], 0.0075, places=4)

    def test_pressure(self):
        result = gnn.pressure_experiment(*self.mesh, self.source)
        _, _, bound, jacobi, gradient = result
        np.testing.assert_allclose(bound[[8, 15]], (0.56, 0.29), atol=5e-3)
        self.assertEqual(np.argmax(bound < 0.1), 28)
        self.assertAlmostEqual(jacobi[30], 0.90, places=2)
        self.assertAlmostEqual(gradient[30], 0.25, places=2)
        self.assertTrue(np.all(gradient >= bound - 1e-9))

    def test_rollout_and_memory(self):
        for rho, bound in ((0.98, 0.43), (1.02, 3.1)):
            self.assertAlmostEqual(0.01 * (rho**100 - 1) / (rho - 1), bound, delta=0.03)
        self.assertAlmostEqual(15 * 15e6 * 128 * 4 / 1e9, 115, delta=0.5)

    def test_exercises(self):
        self.assertEqual((132 * 64, 129 * 64), (8448, 8256))
        self.assertEqual(10 * (8448 + 8256), 167_040)
        self.assertAlmostEqual(2 / 0.005, 400)
        self.assertAlmostEqual(1.28 / 0.005, 4**4)


if __name__ == "__main__":
    unittest.main()
