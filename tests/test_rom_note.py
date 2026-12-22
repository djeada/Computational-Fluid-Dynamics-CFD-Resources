"""Every number quoted in the note Reduced-Order Modeling."""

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


A = np.array([[4.0, -1, 0], [-1, 4, -1], [0, -1, 4]])
V = np.array([[1 / 2**0.5, 0], [0, 1], [1 / 2**0.5, 0]])


def deim_points(modes):
    points = [int(np.argmax(np.abs(modes[:, 0])))]
    for k in range(1, modes.shape[1]):
        c = np.linalg.solve(modes[points][:, :k], modes[points, k])
        rest = modes[:, k] - modes[:, :k] @ c
        points.append(int(np.argmax(np.abs(rest))))
    return points


class HandExampleTests(unittest.TestCase):
    def test_three_unknowns(self):
        f = np.array([1.0, 2, 2])
        u = np.linalg.solve(A, f)
        np.testing.assert_allclose(u, [0.446, 0.786, 0.696], atol=6e-4)
        r = np.linalg.solve(V.T @ A @ V, V.T @ f)
        np.testing.assert_allclose(r, [0.808, 0.786], atol=6e-4)
        np.testing.assert_allclose(V @ r, [0.571, 0.786, 0.571], atol=6e-4)
        error = np.linalg.norm(V @ r - u)
        self.assertAlmostEqual(error, 0.177, places=3)
        self.assertAlmostEqual(error / np.linalg.norm(u), 0.155, places=3)

    def test_symmetric_load_is_exact(self):
        f = np.array([1.0, 2, 1])
        r = np.linalg.solve(V.T @ A @ V, V.T @ f)
        np.testing.assert_allclose(V @ r, np.linalg.solve(A, f))

    def test_queries(self):
        self.assertAlmostEqual(1000 * 2 / 24, 83, delta=0.5)
        self.assertAlmostEqual(101 / (2 - 1 / 3600), 50.5, places=1)


class DeimTests(unittest.TestCase):
    def test_gaussian_family(self):
        x = np.linspace(0, 1, 200)
        f = np.exp(-np.linspace(1, 20, 50) * x[:, None] ** 2)
        test = np.exp(-np.linspace(1.3, 19.7, 37) * x[:, None] ** 2)
        modes = np.linalg.svd(f, full_matrices=False)[0]
        for m, best, found in ((4, 0.008, 0.017), (8, 5e-6, 8e-6)):
            u = modes[:, :m]
            p = deim_points(u)
            size = np.linalg.norm(test, axis=0)
            e = np.linalg.norm(test - u @ np.linalg.solve(u[p], test[p]), axis=0)
            b = np.linalg.norm(test - u @ (u.T @ test), axis=0)
            self.assertAlmostEqual((b / size).max() / best, 1, delta=0.1)
            self.assertAlmostEqual((e / size).max() / found, 1, delta=0.05)
            factor = np.linalg.norm(np.linalg.inv(u[p]), 2)
            self.assertTrue(8 < factor < 11)

    def test_exercise(self):
        u = np.array([[1.0, 3, 2, 1], [0, 1, -1, 3]]).T
        f = np.array([2.0, 4, 0, 5])
        p = deim_points(u)
        self.assertEqual(p, [1, 3])
        found = u @ np.linalg.solve(u[p], f[p])
        np.testing.assert_allclose(found, [0.875, 4, 0.375, 5])
        q = np.linalg.qr(u)[0]
        self.assertAlmostEqual(np.linalg.norm(f - found), 1.186, places=3)
        self.assertAlmostEqual(np.linalg.norm(f - q @ (q.T @ f)), 1.179, places=3)
        self.assertAlmostEqual(np.linalg.norm(np.linalg.inv(q[p]), 2), 1.52, places=2)


class ScriptTests(unittest.TestCase):
    def test_families(self):
        s = load("plots/rom_n_width_decay")
        x, mus = np.linspace(0, 1, s.N_X), np.linspace(0, 1, s.N_MU)
        worst = [
            s.projection_errors(s.snapshot_matrix(f, x, mus), 100)[1]
            for f in s.FAMILIES.values()
        ]
        np.testing.assert_allclose(
            [w[4] for w in worst], [0.02, 0.79, 0.36], atol=0.005
        )
        self.assertLess(worst[0][19], 2e-12)
        np.testing.assert_allclose([w[19] for w in worst[1:]], [0.007, 0.17], atol=5e-3)
        self.assertAlmostEqual(worst[2][99], 0.057, places=3)


class ExerciseTests(unittest.TestCase):
    def test_step(self):
        n, theta = 10, np.linspace(0, 1, 101)
        self.assertAlmostEqual(np.sqrt((theta * (1 - theta) / n).max()), 0.5 / n**0.5)

    def test_third_block(self):
        v3 = np.array([1, 0, -1]) / 2**0.5
        np.testing.assert_allclose(A @ v3, 4 * v3)
        self.assertAlmostEqual(v3 @ [1, 2, 2] / 4, -0.177, places=3)


if __name__ == "__main__":
    unittest.main()
