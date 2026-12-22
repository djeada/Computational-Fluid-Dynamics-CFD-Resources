"""Limits in which the ghost-cell example used to return nan or fail."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/algorithms/ghost_cell_boundary_conditions/main.py"
spec = importlib.util.spec_from_file_location("ghost_cell_boundary_conditions", PATH)
ghost = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ghost)


class LimitTests(unittest.TestCase):
    def test_exact_solution_for_a_long_fin(self):
        # cosh(1000) overflows; the solution is exp(-m x) / m near the base.
        x = np.array([0.0, 0.001, 0.5])
        with np.errstate(over="raise", invalid="raise"):
            theta = ghost.exact_solution(x, m=1000.0)
        np.testing.assert_allclose(theta, np.exp(-1000 * x) / 1000, atol=1e-15)

    def test_exact_solution_without_side_loss(self):
        theta = ghost.exact_solution(np.array([0.0, 1.0]), m=0.0, q=1.0, bi=2.0)
        np.testing.assert_allclose(theta, [1.5, 0.5])
        near = ghost.exact_solution(np.array([0.0, 1.0]), m=1e-6, q=1.0, bi=2.0)
        np.testing.assert_allclose(near, theta, rtol=1e-9)

    def test_exact_solution_satisfies_the_problem(self):
        m, bi, e = 1.7, 3.0, 1e-5

        def f(x):
            return ghost.exact_solution(np.array([x]), m=m, q=1.0, bi=bi)[0]

        self.assertAlmostEqual((f(e) - f(-e)) / (2 * e), -1, places=6)
        self.assertAlmostEqual((f(1 + e) - f(1 - e)) / (2 * e), -bi * f(1.0), places=6)
        e = 1e-3
        curvature = (f(0.4 + e) - 2 * f(0.4) + f(0.4 - e)) / e**2
        self.assertAlmostEqual(curvature, m**2 * f(0.4), places=5)

    def test_insulated_tip(self):
        # Bi = 0 divided by zero in the finite-volume solver.
        for order in (1, 2):
            x, theta = ghost.solve_fv(200, order, bi=0.0)
            np.testing.assert_allclose(
                theta, ghost.exact_solution(x, bi=0.0), atol=1e-5
            )


if __name__ == "__main__":
    unittest.main()
