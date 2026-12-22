"""Every number quoted in the note on parametrized variational problems."""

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


class WallTests(unittest.TestCase):
    def solve(self, mu):
        a = np.array([[2.0, -2], [-2, 2 + 2 * mu]])
        return np.linalg.solve(a, [1.0, 0.0])

    def test_solution_and_bounds(self):
        x = np.array([[2.0, -2], [-2, 4]])
        load_norm = np.sqrt(np.array([1, 0]) @ np.linalg.solve(x, [1, 0]))
        self.assertAlmostEqual(load_norm, 1)
        for mu, bound, size in ((0.1, 10, 7.11), (1, 1, 1), (10, 1, 0.711)):
            u = self.solve(mu)
            np.testing.assert_allclose(u, [0.5 + 0.5 / mu, 0.5 / mu])
            self.assertAlmostEqual(np.sqrt(u @ x @ u), size, delta=6e-3)
            self.assertAlmostEqual(np.sqrt(u @ x @ u), ((1 + mu**-2) / 2) ** 0.5)
            self.assertAlmostEqual(load_norm / min(1, mu), bound)
        self.assertAlmostEqual(self.solve(0.1)[0], 5.5)


class ThermalBlockTests(unittest.TestCase):
    def test_heated_edge(self):
        s = load("algorithms/reduced_basis_thermal_block")
        model = s.build_model()
        ops = s.affine_operators(model)
        for mu, value in (
            (s.EXAMPLE_MU, 1.08),
            ((1, 1, 1), 1),
            ((0.1,) * 3, 7.07),
            ((10,) * 3, 0.24),
        ):
            u = s.truth_solve(model, ops, np.array(mu, dtype=float))
            self.assertAlmostEqual(model.load @ u, value, delta=6e-3)


class AdvectionDiffusionTests(unittest.TestCase):
    def test_table(self):
        for mu, ratio, simple, size, bound in (
            (1, 1.01, 1.32, 0.286, 0.289),
            (0.1, 1.88, 4.18, 2.00, 2.89),
            (0.01, 15.9, 32.8, 7.00, 28.9),
        ):
            exact = np.sqrt(1 + 1 / (2 * np.pi * mu) ** 2)
            self.assertAlmostEqual(exact / ratio, 1, delta=4e-3)
            self.assertAlmostEqual((1 + 1 / (np.pi * mu)) / simple, 1, delta=4e-3)
            self.assertAlmostEqual(script.exact_norm(mu) / size, 1, delta=4e-3)
            self.assertAlmostEqual(1 / np.sqrt(12) / mu / bound, 1, delta=4e-3)
            alpha, gamma = script.constants(100, mu)
            self.assertAlmostEqual(alpha, mu)
            self.assertAlmostEqual(gamma / alpha / exact, 1, delta=2e-3)

    def test_air(self):
        self.assertAlmostEqual(1e5 / (2 * np.pi), 16000, delta=100)


class ExerciseTests(unittest.TestCase):
    def test_conduction(self):
        self.assertAlmostEqual(1 / np.pi, 0.318, places=3)
        self.assertAlmostEqual(1 / np.pi / 0.1, 3.18, places=2)
        self.assertAlmostEqual(1 / (2 * 3**0.5 * 0.1), 2.89, places=2)

    def test_reaction(self):
        self.assertAlmostEqual(np.sqrt(1 + 10 / np.pi**2), 1.419, places=3)

    def test_moving_interface(self):
        d, k = 0.3, 5.0
        left, right = 1 / d, k / (1 - d)
        a = np.array([[left, -left], [-left, left + right]])
        u = np.linalg.solve(a, [1.0, 0.0])
        self.assertAlmostEqual(u[0], d + (1 - d) / k)
        self.assertAlmostEqual(left, 2 / (2 * d))


if __name__ == "__main__":
    unittest.main()
