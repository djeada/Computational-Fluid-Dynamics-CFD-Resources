"""Every number quoted in notes/numerical/fem/intro.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1] / "scripts/algorithms/fem_1d_poisson/main.py"
spec = importlib.util.spec_from_file_location("fem_1d_poisson", PATH)
fem = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fem)


def triangle_stiffness(corners):
    x, y = np.array(corners, dtype=float).T
    twice_area = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])
    slopes = np.array(
        [np.roll(y, -1) - np.roll(y, -2), np.roll(x, -2) - np.roll(x, -1)]
    )
    slopes = slopes / twice_area
    return slopes, twice_area / 2 * slopes.T @ slopes


class HandExampleTests(unittest.TestCase):
    def test_two_elements(self):
        # Unit load and natural condition u'(1) = g at the right end.
        k, load, *_ = fem.assemble(2, 1, np.ones_like)
        np.testing.assert_allclose(k.toarray(), [[2, -2, 0], [-2, 4, -2], [0, -2, 2]])
        np.testing.assert_allclose(load, [0.25, 0.5, 0.25])
        for g, middle, end in ((0, 3 / 8, 1 / 2), (1, 7 / 8, 3 / 2)):
            u = np.linalg.solve(k.toarray()[1:, 1:], load[1:] + [0, g])
            np.testing.assert_allclose(u, [middle, end])
            exact = (1 + g) * np.array([0.5, 1]) - np.array([0.5, 1]) ** 2 / 2
            np.testing.assert_allclose(u, exact)

    def test_quadratic_element(self):
        k, load = fem.element_matrices(0, 0.5, 2, np.ones_like)
        matrix = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]])
        np.testing.assert_allclose(k, matrix / 1.5, atol=1e-12)
        np.testing.assert_allclose(load, 0.5 / 6 * np.array([1, 4, 1]))

    def test_triangle_and_five_point_formula(self):
        for h in (1.0, 0.1):
            slopes, k = triangle_stiffness([(0, 0), (h, 0), (0, h)])
            np.testing.assert_allclose(slopes * h, [[-1, 1, 0], [-1, 0, 1]], atol=1e-12)
            np.testing.assert_allclose(
                k, [[1, -0.5, -0.5], [-0.5, 0.5, 0], [-0.5, 0, 0.5]], atol=1e-12
            )
        # Six triangles around the node (1, 1) of a 3 x 3 patch.
        matrix = np.zeros((9, 9))
        for i in range(2):
            for j in range(2):
                a, b, c, d = (i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1)
                for corners in ((a, b, c), (d, c, b)):
                    nodes = [x + 3 * y for x, y in corners]
                    matrix[np.ix_(nodes, nodes)] += triangle_stiffness(corners)[1]
        row = [0, -1, 0, -1, 4, -1, 0, -1, 0]
        np.testing.assert_allclose(matrix[4], row, atol=1e-12)


class ConvergenceTests(unittest.TestCase):
    def test_nodal_values(self):
        _, nodes, _, u = fem.solve(4, 1)
        self.assertLess(np.abs(u - fem.exact_solution(nodes)).max(), 5e-15)

    def test_smooth_solution(self):
        linear = fem.convergence(1, (128, 1183))[1]
        quadratic = fem.convergence(2, (128, 61))[1]
        np.testing.assert_allclose(linear, [8.531e-5, 9.99e-7], rtol=1e-3)
        np.testing.assert_allclose(quadratic, [1.037e-7, 9.58e-7], rtol=1e-3)
        self.assertEqual(np.ceil(128 * (8.531e-5 / 1e-6) ** 0.5), 1183)
        needed = 128 / (1e-6 / 1.037e-7) ** (1 / 3)
        self.assertAlmostEqual(needed, 60.1, places=1)

    def test_singular_solution(self):
        equal = [fem.singular_h1_error(n) for n in (16, 256)]
        self.assertAlmostEqual(equal[0] / equal[1], 2, delta=0.4)
        self.assertAlmostEqual(equal[1], 0.089, places=3)
        graded = [fem.singular_h1_error(n, fem.GRADING) for n in (128, 256)]
        self.assertAlmostEqual(graded[1], 0.003, delta=5e-4)
        self.assertAlmostEqual(graded[0] / graded[1], 2, delta=0.1)
        # The chord formula against direct integration away from the singularity.
        x = np.linspace(0.5, 1, 200001)
        error = 0.75 * x**-0.25 - (1 - 0.5**0.75) / 0.5
        direct = np.sum(0.5 * (error[1:] ** 2 + error[:-1] ** 2)) * (x[1] - x[0])
        chord = fem.singular_h1_error(2) ** 2 - fem.singular_h1_error(1) ** 2 * 0.5**0.5
        self.assertAlmostEqual(direct, chord, places=8)


class FlowTests(unittest.TestCase):
    def test_convection(self):
        x, plain = fem.convection(10, 50)
        self.assertAlmostEqual(plain.max(), 1.43, places=2)
        _, upwinded = fem.convection(10, 50, supg=True)
        np.testing.assert_allclose(upwinded, fem.convection_exact(x, 50), atol=1e-12)
        self.assertEqual(50 / 10, 5)
        # No overshoot at the limit, cell Peclet number 2.
        self.assertLessEqual(fem.convection(25, 50)[1].max(), 1 + 1e-12)
        self.assertGreater(fem.convection(24, 50)[1].max(), 1 + 1e-6)


class ExerciseTests(unittest.TestCase):
    def test_three_elements(self):
        _, _, _, u = fem.solve(3, 1, np.ones_like)
        np.testing.assert_allclose(u[1:3], 1 / 9)
        self.assertAlmostEqual(0.5 * 0.5 * 0.5 - 1 / 9, 1 / 72)
        self.assertAlmostEqual(1 / 72, 0.0139, places=4)

    def test_variable_conductivity(self):
        mean = np.mean(1 + np.linspace(0.5, 1, 11))
        self.assertAlmostEqual(mean, 1.75)
        stiffness, _ = fem.p1_matrices(np.array([0.5, 1.0]), mean)
        np.testing.assert_allclose(stiffness[1], 3.5)


if __name__ == "__main__":
    unittest.main()
