"""Fixes to the Riemann-solver example: cell averages and Newton convergence."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/algorithms/riemann_solver_comparison/main.py"
spec = importlib.util.spec_from_file_location("riemann_solver_comparison", PATH)
riemann = importlib.util.module_from_spec(spec)
spec.loader.exec_module(riemann)


class RiemannExampleTests(unittest.TestCase):
    def test_initial_cells_hold_averages_when_the_diaphragm_cuts_one(self):
        for n, x0 in ((100, 0.5), (101, 0.5), (50, 0.33)):
            problem = dict(riemann.PROBLEMS["sod"], x0=x0)
            _, U = riemann.initial_state(problem, n)
            left = riemann.conservative(*problem["left"])
            right = riemann.conservative(*problem["right"])
            np.testing.assert_allclose(U.mean(axis=1), x0 * left + (1 - x0) * right)

    def test_newton_iteration_stops_when_it_has_converged(self):
        rng = np.random.default_rng(0)
        rho_l, rho_r, p_l, p_r = np.exp(rng.uniform(-7, 7, (4, 2000)))
        c_l, c_r = (np.sqrt(1.4 * p / rho) for p, rho in ((p_l, rho_l), (p_r, rho_r)))
        u_l = rng.uniform(-3, 3, 2000) * c_l
        u_r = u_l + rng.uniform(-3, 0.99, 2000) * 5 * (c_l + c_r)
        left, right = (rho_l, u_l, p_l), (rho_r, u_r, p_r)
        p_star, _, iterations = riemann.star_state(left, right)
        self.assertLess(iterations, 30)  # the old tolerance ran to the limit of 100
        jump_l = riemann.pressure_function(p_star, rho_l, p_l, c_l)[0]
        jump_r = riemann.pressure_function(p_star, rho_r, p_r, c_r)[0]
        scale = np.abs(u_r - u_l) + c_l + c_r
        self.assertLess(np.max(np.abs(jump_l + jump_r + u_r - u_l) / scale), 1e-12)


if __name__ == "__main__":
    unittest.main()
