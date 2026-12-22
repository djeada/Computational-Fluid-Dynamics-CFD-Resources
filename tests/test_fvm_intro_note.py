"""Every number quoted in the finite-volume introduction, notes/numerical/fvm/intro.md."""

import importlib.util
import unittest
from math import exp
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/algorithms/fvm_convection_diffusion_1d/main.py"
spec = importlib.util.spec_from_file_location("fvm_convection_diffusion_1d", PATH)
fvm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fvm)


class FiveCellTests(unittest.TestCase):
    def test_equations(self):
        a_w, a_e, a_p, b, _, _ = fvm.assemble(5, 0.1, "central")
        np.testing.assert_allclose(a_w, [0, 0.55, 0.55, 0.55, 0.55])
        np.testing.assert_allclose(a_e, [0.45, 0.45, 0.45, 0.45, 0])
        np.testing.assert_allclose(a_p, [1.55, 1, 1, 1, 1.45])
        np.testing.assert_allclose(b, [1.1, 0, 0, 0, 0])

    def test_tables(self):
        table = {
            (0.1, "central"): [0.9421, 0.8006, 0.6276, 0.4163, 0.1579],
            (0.1, "exact"): [0.9388, 0.7964, 0.6225, 0.4100, 0.1505],
            (2.5, "central"): [1.0356, 0.8694, 1.2573, 0.3521, 2.4644],
            (2.5, "upwind"): [0.9998, 0.9987, 0.9921, 0.9524, 0.7143],
            (2.5, "exact"): [1, 1, 1, 0.9994, 0.9179],
        }
        x = np.array([0.1, 0.3, 0.5, 0.7, 0.9])
        for (velocity, scheme), quoted in table.items():
            if scheme == "exact":
                phi = fvm.exact_solution(x, velocity)
            else:
                _, phi, _ = fvm.solve(5, velocity, scheme)
            np.testing.assert_allclose(phi, quoted, atol=5.1e-5, rtol=0)
        _, phi, _ = fvm.solve(5, 0.1, "central")
        self.assertLess(np.abs(phi - fvm.exact_solution(x, 0.1)).max(), 0.008)

    def test_flux_is_the_same_everywhere(self):
        for velocity, flux in ((0.1, 0.1579), (2.5, 2.4644)):
            _, phi, _ = fvm.solve(5, velocity, "central")
            faces = fvm.face_fluxes(5, velocity, "central", phi)
            np.testing.assert_allclose(faces, flux, atol=5.1e-5, rtol=0)
        self.assertAlmostEqual(0.1 * (1 + 1 / (exp(1) - 1)), 0.1582, places=4)

    def test_growth_factors(self):
        for pe, exact, central, upwind in (
            (0.2, 1.2214, 1.2222, 1.2),
            (5, 148.4, -2.333, 6.0),
            (4, 54.6, -3.0, 5.0),
        ):
            self.assertAlmostEqual(exp(pe), exact, delta=0.05 if pe > 1 else 5e-5)
            self.assertAlmostEqual((2 + pe) / (2 - pe), central, delta=4e-4)
            self.assertAlmostEqual(1 + pe, upwind)

    def test_cell_size_limits(self):
        self.assertAlmostEqual(2 * 0.1 / 2.5, 0.08)
        self.assertAlmostEqual(2 * 1.5e-5 / 10, 3e-6)


class ExactSolutionTests(unittest.TestCase):
    def test_extreme_peclet_numbers(self):
        # exp(1000) overflowed in an earlier version, and u = 0 gave 0/0.
        x = np.array([0.1, 0.5, 0.9])
        np.testing.assert_allclose(fvm.exact_solution(x, 100.0), 1.0)
        np.testing.assert_allclose(fvm.exact_solution(x, -100.0), 0.0, atol=1e-12)
        np.testing.assert_allclose(fvm.exact_solution(x, 0.0), 1 - x)

    def test_reversed_flow_is_the_mirror_image(self):
        for scheme in fvm.SCHEMES:
            _, right, _ = fvm.solve(20, 2.5, scheme)
            _, left, _ = fvm.solve(20, -2.5, scheme)
            np.testing.assert_allclose(left, 1 - right[::-1], atol=1e-10)


class ShockTests(unittest.TestCase):
    def test_shock_speeds(self):
        for n, conservative, speed in (
            (100, True, 0.80),
            (1600, True, 0.80),
            (100, False, 0.66),
            (1600, False, 0.67),
        ):
            x, u = fvm.burgers_shock(n, 1.0, conservative)
            travelled = fvm.shock_position(x, u) - 0.5
            self.assertAlmostEqual(travelled, speed, delta=5e-3)


class ExerciseTests(unittest.TestCase):
    def test_three_cells(self):
        _, phi, _ = fvm.solve(3, 0.1, "central")
        np.testing.assert_allclose(phi, [0.9044, 0.6369, 0.2622], atol=5.1e-5, rtol=0)
        flux = fvm.face_fluxes(3, 0.1, "central", phi)[0]
        self.assertAlmostEqual(flux, 0.1573, places=4)
        self.assertAlmostEqual(1 - flux / 0.15820, 0.005, delta=5e-4)
        self.assertAlmostEqual(1 - 0.15789 / 0.15820, 0.002, delta=5e-4)


if __name__ == "__main__":
    unittest.main()
