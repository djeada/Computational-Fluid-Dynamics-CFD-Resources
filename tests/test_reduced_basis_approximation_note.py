"""Every number quoted in the note Reduced Basis Approximation."""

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


A1 = np.array([[2.0, -1, 0], [-1, 2, -1], [0, -1, 2]])
F = np.ones(3)


class RodTests(unittest.TestCase):
    def setUp(self):
        self.a = A1 + np.eye(3)
        self.u = np.linalg.solve(self.a, F)

    def test_one_vector(self):
        z = F / 3**0.5
        self.assertAlmostEqual(z @ A1 @ z, 2 / 3)
        ur = (z @ F) / (2 / 3 + 1)
        self.assertAlmostEqual(ur, 1.039, places=3)
        un = z * ur
        np.testing.assert_allclose(un, 0.6)
        np.testing.assert_allclose(self.u, [0.571, 0.714, 0.571], atol=5e-4)
        error = np.linalg.norm(self.u - un)
        r = F - self.a @ un
        np.testing.assert_allclose(r, [-0.2, 0.4, -0.2])
        values = np.linalg.eigvalsh(self.a)
        self.assertAlmostEqual(values[0], 1.586, places=3)
        bound = np.linalg.norm(r) / values[0]
        self.assertAlmostEqual(np.linalg.norm(r), 0.490, places=3)
        self.assertAlmostEqual(error, 0.121, places=3)
        self.assertAlmostEqual(bound, 0.309, places=3)
        self.assertAlmostEqual(bound / error, 2.55, places=2)
        self.assertAlmostEqual(values[2] / values[0], 2.78, places=2)
        self.assertAlmostEqual(np.linalg.norm(r) / 2, 0.245, places=3)
        self.assertAlmostEqual(np.linalg.norm(r) / error, 4, delta=0.05)
        # output
        gap = F @ self.u - F @ un
        self.assertAlmostEqual(F @ self.u, 1.857, places=3)
        self.assertAlmostEqual(gap, 0.057, places=3)
        self.assertAlmostEqual(gap / (F @ self.u), 0.031, places=3)
        self.assertAlmostEqual(error / np.linalg.norm(self.u), 0.11, places=2)
        self.assertAlmostEqual(r @ r / values[0], 0.151, places=3)
        self.assertAlmostEqual(r @ r / values[0] / gap, 2.65, places=2)

    def test_two_snapshots_are_exact(self):
        s = np.column_stack([np.linalg.solve(A1 + m * np.eye(3), F) for m in (0, 10)])
        np.testing.assert_allclose(s[:, 0], [1.5, 2, 1.5])
        np.testing.assert_allclose(s[:, 1], [0.0915, 0.0986, 0.0915], atol=6e-5)
        z = np.linalg.qr(s)[0]
        un = z @ np.linalg.solve(z.T @ self.a @ z, z.T @ F)
        np.testing.assert_allclose(un, self.u)

    def test_singular_values(self):
        s = np.array([10, 4, 1.5, 0.5, 0.2]) ** 2
        np.testing.assert_allclose(
            np.cumsum(s) / s.sum(), [0.8436, 0.9786, 0.9976, 0.9997, 1], atol=6e-5
        )


class ThermalBlockTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = load("algorithms/reduced_basis_thermal_block")
        cls.model = cls.s.build_model()
        cls.rb, cls.ops, cls.history, _, cls.test = cls.s.greedy(cls.model)

    def test_sizes(self):
        self.assertEqual(self.model.load.size, 4160)
        self.assertEqual((self.s.N_TRAIN, self.s.N_TEST, self.s.N_MAX), (1000, 50, 25))

    def test_history(self):
        h = self.history
        self.assertAlmostEqual(h["bound"][0], 32, delta=0.1)
        self.assertAlmostEqual(h["bound"][-1], 1.6e-7, delta=1e-8)
        self.assertAlmostEqual(h["naive"][-1], 1e-6, delta=2e-7)
        np.testing.assert_allclose(
            h["selected"][:4],
            [[1, 1, 1], [9.3, 8.4, 0.1], [0.1, 6.7, 4.8], [6.5, 0.1, 9.2]],
            atol=0.06,
        )

    def worst_error(self, parameters):
        x = self.rb.inner
        z = np.column_stack(
            [self.s.truth_solve(self.model, self.ops, mu) for mu in parameters]
        )
        for _ in range(2):
            z = z @ np.linalg.inv(np.linalg.cholesky(z.T @ (x @ z))).T
        worst = 0.0
        for mu in self.test:
            u = self.s.truth_solve(self.model, self.ops, mu)
            a = self.s.assemble_affine(self.ops, mu)
            e = u - z @ np.linalg.solve(z.T @ (a @ z), z.T @ self.model.load)
            worst = max(worst, np.sqrt(e @ (x @ e) / (u @ (x @ u))))
        return worst

    def test_greedy_against_random(self):
        chosen = self.worst_error(self.history["selected"][:15])
        drawn = [
            self.worst_error(self.s.sample_parameters(np.random.default_rng(k), 15, 3))
            for k in range(7)
        ]
        self.assertAlmostEqual(100 * chosen, 0.028, places=3)
        self.assertAlmostEqual(100 * np.median(drawn), 0.11, delta=0.005)


class LimitTests(unittest.TestCase):
    def test_ratio(self):
        self.assertAlmostEqual(np.hypot(1, 100 / (2 * np.pi)), 16, delta=0.1)
        self.assertAlmostEqual(1e5 / (2 * np.pi) / 1000, 16, delta=0.1)


if __name__ == "__main__":
    unittest.main()
