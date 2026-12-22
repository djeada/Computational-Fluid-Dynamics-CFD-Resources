"""Every number quoted in the note on dealing with nonlinearity."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    path = SCRIPTS / name / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


nl = load("algorithms/picard_vs_newton")


class ScalarTests(unittest.TestCase):
    def test_table(self):
        root = nl.SCALAR_ROOT
        self.assertAlmostEqual(root, 0.7913, places=4)
        picard = nl.scalar_iterates(nl.scalar_picard, 1.0, 4)
        newton = nl.scalar_iterates(nl.scalar_newton, 1.0, 3)
        np.testing.assert_allclose(
            picard, [1, 0.75, 0.8, 0.7894737, 0.7916667], atol=6e-8
        )
        np.testing.assert_allclose(newton, [1, 0.8, 0.7913043, 0.7912878], atol=6e-8)
        errors = [2.1e-1, -4.1e-2, 8.7e-3, -1.8e-3, 3.8e-4]
        np.testing.assert_allclose(picard - root, errors, rtol=0.03)
        np.testing.assert_allclose(
            newton - root, [2.1e-1, 8.7e-3, 1.7e-5, 5.9e-11], rtol=0.03
        )

    def test_rates(self):
        root = nl.SCALAR_ROOT
        self.assertAlmostEqual(-3 / (3 + root) ** 2, -0.21, places=2)
        self.assertAlmostEqual(1 / (3 + 2 * root), 0.22, places=2)
        self.assertAlmostEqual(0.22 * 8.7e-3**2 / 1.7e-5, 1, delta=0.03)


class BurgersTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x, cls.h, cls.easy, cls.hard = nl.run()
        cls.solution = cls.easy["Newton"][0]

    def test_iteration_counts(self):
        counts = [len(r[2]) - 1 for r in self.easy.values()]
        self.assertEqual(counts, [200, 28, 7])
        self.assertAlmostEqual(self.easy["Picard"][2][-1], 0.04, places=2)
        counts = [len(r[2]) - 1 for r in self.hard.values()]
        self.assertEqual(counts, [2, 2, 20, 34])
        slow = nl.picard(nl.linear_guess(self.x), self.h, alpha=0.3)
        self.assertEqual(len(slow[2]) - 1, 75)

    def test_newton_errors(self):
        errors = nl.error_sequence(self.easy["Newton"][1], self.solution)
        np.testing.assert_allclose(
            errors[3:7], [9.6e-2, 4.0e-3, 7.5e-6, 2.4e-11], rtol=0.02
        )
        self.assertAlmostEqual(self.easy["Newton"][1][1].max(), 2.7, delta=0.06)
        first = np.max(np.abs(self.hard["Newton, full steps"][1][1]))
        self.assertAlmostEqual(first, 21, delta=0.6)
        self.assertGreater(self.hard["Newton, full steps"][2][-1], 1e13)

    def test_picard_eigenvalues(self):
        u, n = self.solution, len(self.solution) - 2

        def step(v):
            return nl.picard(v, self.h, max_iter=1, tol=0)[0][1:-1]

        g = np.empty((n, n))
        for j in range(n):
            e = np.zeros(n + 2)
            e[j + 1] = 1e-6
            g[:, j] = (step(u + e) - step(u - e)) / 2e-6
        values = np.linalg.eigvals(g)
        worst = values[np.argmax(np.abs(values))]
        self.assertAlmostEqual(worst.real, -0.94, places=2)
        self.assertAlmostEqual(abs(worst.imag), 0.24, places=2)
        self.assertAlmostEqual(abs(worst), 0.97, places=2)
        relaxed = 0.3 + 0.7 * worst
        self.assertAlmostEqual(relaxed.real, -0.36, places=2)
        self.assertAlmostEqual(abs(relaxed.imag), 0.17, places=2)
        self.assertAlmostEqual(np.max(np.abs(0.3 + 0.7 * values)), 0.40, places=2)
        self.assertAlmostEqual(np.max(np.abs(0.7 + 0.3 * values)), 0.70, places=2)


class ExerciseTests(unittest.TestCase):
    def test_second_boat(self):
        root = (np.sqrt(5) - 1) / 2
        self.assertAlmostEqual(root, 0.618034, places=6)
        v = nl.scalar_iterates(lambda v: 1 / (1 + v), 1.0, 4)
        np.testing.assert_allclose(v[1:], [0.5, 0.6667, 0.6, 0.625], atol=5e-5)
        self.assertAlmostEqual(-1 / (1 + root) ** 2, -0.382, places=3)
        v = nl.scalar_iterates(lambda v: (1 + v * v) / (1 + 2 * v), 1.0, 2)
        np.testing.assert_allclose(v[1:], [0.6667, 0.6190], atol=5e-5)

    def test_relaxation(self):
        alpha = np.linspace(0, 1, 2001)
        radius = np.maximum(np.abs(1 - 1.9 * alpha), np.abs(1 - 0.5 * alpha))
        self.assertAlmostEqual(alpha[np.argmin(radius)], 0.833, places=3)
        self.assertAlmostEqual(radius.min(), 0.583, delta=1e-3)

    def test_flat_tangent(self):
        v = nl.scalar_iterates(nl.scalar_newton, -1.4, 8)
        self.assertAlmostEqual(v[1], 24.8)
        self.assertAlmostEqual(v[8], 0.7912878, places=7)
        self.assertGreater(abs(v[7] - nl.SCALAR_ROOT), 5e-6)


if __name__ == "__main__":
    unittest.main()
