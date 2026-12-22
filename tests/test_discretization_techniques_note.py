"""Every number quoted in the note Truth Discretization."""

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


script = load("algorithms/parametrized_advection_diffusion")


def poisson(n):
    h = 1 / n
    m = n - 1
    a = (2 * np.eye(m) - np.eye(m, k=1) - np.eye(m, k=-1)) / h
    return a, np.full(m, h), np.linalg.solve(a, np.full(m, h))


class FourCellTests(unittest.TestCase):
    def test_solution(self):
        a, f, u = poisson(4)
        np.testing.assert_allclose(a, [[8, -4, 0], [-4, 8, -4], [0, -4, 8]])
        np.testing.assert_allclose(u, [0.09375, 0.125, 0.09375])
        self.assertAlmostEqual(u @ a @ u, 0.0781, places=4)
        self.assertAlmostEqual(u @ u, 0.0332, places=4)
        self.assertAlmostEqual(1 / 12 - u @ a @ u, 0.25**2 / 12)
        self.assertAlmostEqual(0.25 / 12**0.5, 0.0722, places=4)
        self.assertAlmostEqual(1 / 12**0.5, 0.2887, places=4)
        fine = poisson(8)[2]
        self.assertAlmostEqual(fine @ fine / (u @ u), 2, delta=0.02)

    def test_two_cells(self):
        a, _, u = poisson(2)
        self.assertAlmostEqual(u[0], 0.125)
        self.assertAlmostEqual(u @ a @ u, 0.0625)
        self.assertAlmostEqual((1 / 12 - 0.0625) * 12, 0.25)


class AdvectionTests(unittest.TestCase):
    def test_ten_cells(self):
        mu, x = 0.01, np.linspace(0, 1, 11)
        u = script.solve(10, mu)
        self.assertAlmostEqual(u[9], 1.60, places=2)
        self.assertAlmostEqual(script.exact(x, mu)[9], 0.90, places=2)
        galerkin = script.errors(u, mu)[0]
        best = script.errors(script.exact(x, mu), mu)[0]
        self.assertAlmostEqual(galerkin, 8.24, places=2)
        self.assertAlmostEqual(best, 6.32, places=2)
        self.assertAlmostEqual(galerkin / best, 1.30, places=2)
        self.assertAlmostEqual(script.exact_norm(mu), 7.00, places=2)
        supg = script.solve(10, mu, True)
        np.testing.assert_allclose(supg, script.exact(x, mu), atol=1e-4)

    def test_finer_meshes(self):
        for n, share in ((100, 0.28), (200, 0.145)):
            error = script.errors(script.solve(n, 0.01), 0.01)[0]
            self.assertAlmostEqual(error / script.exact_norm(0.01), share, delta=5e-3)

    def test_reduced_basis_floors(self):
        for n, floor in ((100, 0.15), (800, 0.018)):
            to_truth, to_exact = script.reduced_basis_study(n)
            self.assertAlmostEqual(to_truth[-1], 2.4e-4, delta=1e-5)
            self.assertAlmostEqual(to_exact[-1] / floor, 1, delta=0.03)


class ExerciseTests(unittest.TestCase):
    def test_cost(self):
        self.assertAlmostEqual(1e18 / 8000 / 1e14, 1.25)
        self.assertAlmostEqual(1e9 / 3.156e7, 32, delta=0.5)

    def test_cells_for_one_percent(self):
        curvature = np.sqrt(0.01 / 2) / 0.01**2
        self.assertAlmostEqual(curvature, 707, delta=0.2)
        slope = curvature / 12**0.5 / 7.00
        self.assertAlmostEqual(slope, 29.2, places=1)
        self.assertAlmostEqual(slope / 200, 0.146, places=3)
        self.assertAlmostEqual(slope * 100, 2900, delta=25)
        error = script.errors(script.solve(2900, 0.01), 0.01)[0]
        self.assertAlmostEqual(error / script.exact_norm(0.01), 0.01, delta=1e-4)


if __name__ == "__main__":
    unittest.main()
