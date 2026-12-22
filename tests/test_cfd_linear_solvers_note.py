"""Every number quoted in the note on direct and iterative solvers."""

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


ls = load("algorithms/iterative_linear_solvers")

A = np.array([[4.0, -1, 0], [-1, 4, -1], [0, -1, 4]])
B = np.array([2.0, 4, 10])


def thomas(d, off, b):
    """Return c', b' and the solution for constant diagonals."""
    c, g = [off / d], [b[0] / d]
    for value in b[1:]:
        pivot = d - off * c[-1]
        g.append((value - off * g[-1]) / pivot)
        c.append(off / pivot)
    x = [g[-1]]
    for i in range(len(b) - 2, -1, -1):
        x.insert(0, g[i] - c[i] * x[0])
    return c, g, x


def gauss_seidel(a, b, passes):
    x = np.zeros(len(b))
    for _ in range(passes):
        for i in range(len(b)):
            x[i] += (b[i] - a[i] @ x) / a[i, i]
    return x


class ScriptTests(unittest.TestCase):
    def test_factor_patterns(self):
        # Compare the natural ordering with a plain elimination of the dense matrix.
        n = 6
        a = ls.poisson_matrix(n).toarray()
        pattern = a != 0
        for k in range(n * n):
            rows = np.flatnonzero(pattern[k + 1 :, k]) + k + 1
            pattern[np.ix_(rows, rows)] = True
        found = ls.factor_nonzeros(n).toarray() != 0
        np.testing.assert_array_equal(found, pattern)


class NoteNumberTests(unittest.TestCase):
    def test_small_system(self):
        c, g, x = thomas(4, -1, B)
        np.testing.assert_allclose(x, [1, 2, 3])
        np.testing.assert_allclose(g[:2], [0.5, 1.2])
        self.assertAlmostEqual(c[1], -0.2667, places=4)
        self.assertAlmostEqual(4 + c[1], 3.7333, places=4)
        jacobi = B / 4
        np.testing.assert_allclose(jacobi, [0.5, 1, 2.5])
        jacobi = jacobi + (B - A @ jacobi) / 4
        np.testing.assert_allclose(jacobi, [0.75, 1.75, 2.75])
        np.testing.assert_allclose(
            gauss_seidel(A, B, 1), [0.5, 1.125, 2.7813], atol=5e-5
        )
        np.testing.assert_allclose(
            gauss_seidel(A, B, 2), [0.7813, 1.8906, 2.9727], atol=5.1e-5
        )
        rho = np.max(np.abs(np.linalg.eigvals(np.eye(3) - A / 4)))
        self.assertAlmostEqual(rho, 0.35, places=2)
        self.assertAlmostEqual(rho**2, 0.125)

    def test_fill_in(self):
        self.assertEqual(ls.poisson_matrix(15).nnz, 1065)
        self.assertEqual(ls.factor_nonzeros(15).nnz, 6553)
        self.assertAlmostEqual(
            ls.factor_nonzeros(15, "MMD_AT_PLUS_A").nnz, 3291, delta=100
        )
        self.assertEqual(ls.poisson_matrix(127).nnz, 80137)
        self.assertAlmostEqual(ls.factor_nonzeros(127).nnz / 1e6, 4.1, places=1)
        reordered = ls.factor_nonzeros(127, "MMD_AT_PLUS_A").nnz
        self.assertAlmostEqual(reordered / 1e6, 0.64, places=2)
        bandwidth = 1e7 ** (2 / 3)
        self.assertAlmostEqual(bandwidth, 46000, delta=500)
        self.assertAlmostEqual(1e7 * bandwidth * 8 / 1e12, 3.7, places=1)

    def test_rates(self):
        rho = ls.jacobi_spectral_radius(127)
        self.assertAlmostEqual(rho, 0.99970, places=5)
        self.assertGreater(8 * np.log(10) / -np.log(rho), 60000)
        self.assertAlmostEqual(ls.optimal_omega(63), 1.91, places=2)
        for n, kappa in ((15, 103), (31, 414), (63, 1659), (127, 6640)):
            self.assertAlmostEqual(ls.condition_number(n), kappa, delta=0.6)

    def test_iteration_table(self):
        table = {15: (813, 389, 51, 49, 7), 31: (3040, 1556, 106, 99, 7)}
        for n, counts in table.items():
            for method, count in zip(ls.METHODS, counts):
                self.assertEqual(len(ls.solve(method, n)[1]) - 1, count, method)
        for n, counts in ((63, (217, 194, 7)), (127, (435, 388, 7))):
            for method, count in zip(ls.METHODS[2:], counts):
                self.assertEqual(len(ls.solve(method, n)[1]) - 1, count, method)
        # Seven cycles: three smoothing passes, residual and transfers, coarse grids.
        self.assertAlmostEqual(7 * (3 + 1.3) * 4 / 3, 40, delta=1)
        self.assertAlmostEqual(23564 / 40, 600, delta=15)

    def test_two_grids_by_hand(self):
        a = 2 * np.eye(3) - np.eye(3, k=1) - np.eye(3, k=-1)
        b, exact = np.ones(3), np.array([1.5, 2, 1.5])
        np.testing.assert_allclose(a @ exact, b)
        x = b / 3
        r = b - a @ x
        np.testing.assert_allclose(r, [2 / 3, 1, 2 / 3])
        coarse = 0.25 * r[0] + 0.5 * r[1] + 0.25 * r[2]
        self.assertAlmostEqual(coarse, 5 / 6)
        e = 4 * coarse / 2
        x = x + e * np.array([0.5, 1, 0.5])
        np.testing.assert_allclose(x, [1.167, 2, 1.167], atol=5e-4)
        self.assertAlmostEqual(np.max(np.abs(x - exact)), 0.33, places=2)
        y = np.zeros(3)
        for _ in range(3):
            y = y + (b - a @ y) / 3
        np.testing.assert_allclose(y, [0.741, 0.926, 0.741], atol=5e-4)
        self.assertAlmostEqual(np.max(np.abs(y - exact)), 1.07, places=2)

    def test_exercises(self):
        b = np.array([1.0, 2, 7])
        c, g, x = thomas(3, -1, b)
        np.testing.assert_allclose(x, [1, 2, 3])
        np.testing.assert_allclose([c[1], g[1]], [-0.375, 0.875])
        a = A - np.eye(3)
        np.testing.assert_allclose(
            gauss_seidel(a, b, 1), [0.3333, 0.7778, 2.5926], atol=5e-5
        )
        np.testing.assert_allclose(
            gauss_seidel(a, b, 2), [0.5926, 1.7284, 2.9095], atol=5e-5
        )
        rho = np.cos(0.01 * np.pi)
        self.assertAlmostEqual(rho, 0.999507, places=6)
        self.assertAlmostEqual(np.log(1e6) / -np.log(rho), 27990, delta=10)
        rho = 2 * rho / 3
        self.assertAlmostEqual(rho, 0.6663, places=4)
        self.assertAlmostEqual(np.log(1e6) / -np.log(rho), 34, delta=0.1)
        for n, ratio in ((127, 77), (1023, 5000)):
            self.assertAlmostEqual(2 * n**2 / 420, ratio, delta=20 if n > 999 else 0.5)
        k = 0.5 * np.sqrt(1659) * np.log(2e8)
        self.assertAlmostEqual(k, 389, delta=0.5)


if __name__ == "__main__":
    unittest.main()
