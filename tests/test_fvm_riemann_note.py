"""Every number quoted in notes/numerical/fvm/riemann_solvers.md."""

import importlib.util
import unittest
from math import sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    spec = importlib.util.spec_from_file_location(path.name, path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


gas = load(SCRIPTS / "algorithms/riemann_solver_comparison")
burgers = load(SCRIPTS / "algorithms/fvm_convection_diffusion_1d")
sod = load(SCRIPTS / "simulations/sod_shock_tube")

LEFT, RIGHT = (1.0, 0.0, 1.0), (0.125, 0.0, 0.1)
C_L, C_R = sqrt(1.4), sqrt(1.4 * 0.1 / 0.125)


def newton_step(p):
    left = gas.pressure_function(p, 1.0, 1.0, C_L)
    right = gas.pressure_function(p, 0.125, 0.1, C_R)
    return p - (left[0] + right[0]) / (left[1] + right[1])


class BurgersTests(unittest.TestCase):
    def test_godunov_flux(self):
        for left, right, flux in (
            (2, -1, 2),
            (-1, 2, 0),
            (1, -2, 2),
            (1, 3, 0.5),
            (-2, 1, 0),
        ):
            self.assertAlmostEqual(burgers.godunov_burgers_flux(left, right), flux)
        self.assertAlmostEqual((0.5 * 2**2 + 0.5 * 1**2) / 2, 1.25)

    def test_expansion(self):
        x, u = burgers.burgers_fan(40, 0.6, burgers.roe_burgers_flux)
        np.testing.assert_allclose(u, np.sign(x))
        errors = []
        for n in (40, 160, 640):
            x, u = burgers.burgers_fan(n, 0.6, burgers.godunov_burgers_flux)
            errors.append(np.mean(np.abs(u - np.clip(x / 0.6, -1, 1))))
        self.assertLess(errors[1], 0.5 * errors[0])
        self.assertLess(errors[2], 0.5 * errors[1])


class SodTests(unittest.TestCase):
    def test_newton_iteration(self):
        p = 0.55
        for expected in (0.2455, 0.2984, 0.3031):
            p = newton_step(p)
            self.assertAlmostEqual(p, expected, places=4)
        # From p = 1, above the root, the plain step leaves the physical range.
        self.assertAlmostEqual(newton_step(1.0), -0.014, places=3)

    def test_star_state_and_waves(self):
        p, u, _ = gas.star_state(LEFT, RIGHT)
        self.assertAlmostEqual(p, 0.3031, places=4)
        self.assertAlmostEqual(u, 0.9275, delta=5.1e-5)
        rho_left = p ** (1 / 1.4)
        ratio, g = p / 0.1, 0.4 / 2.4
        rho_right = 0.125 * (ratio + g) / (g * ratio + 1)
        self.assertAlmostEqual(rho_left, 0.426, places=3)
        self.assertAlmostEqual(rho_right, 0.266, places=3)
        shock = C_R * sqrt(2.4 / 2.8 * ratio + 0.4 / 2.8)
        self.assertAlmostEqual(shock, 1.7522, places=4)
        c_star = C_L * p ** (1 / 7)
        self.assertAlmostEqual(c_star, 0.9977, places=4)
        for speed, position in (
            (-C_L, 0.263),
            (u - c_star, 0.486),
            (u, 0.685),
            (shock, 0.850),
        ):
            self.assertAlmostEqual(0.5 + 0.2 * speed, position, delta=6e-4)
        fastest = u + sqrt(1.4 * p / rho_right)
        self.assertAlmostEqual(fastest, 2.19, places=2)
        self.assertAlmostEqual(0.9 * 0.005 / 2.19, 2.05e-3, delta=5e-6)
        self.assertEqual(int(np.ceil(0.2 / (0.9 * 0.005 / 2.19))), 98)
        self.assertAlmostEqual(0.9 * 0.005 / C_L, 3.80e-3, delta=5e-6)
        self.assertAlmostEqual(0.9 * 2.19 / C_L, 1.67, places=2)

    def test_mass_fluxes(self):
        states = [gas.conservative(*s)[:, None] for s in (LEFT, RIGHT)]
        for name, flux in (
            ("exact", 0.395),
            ("roe", 0.391),
            ("hllc", 0.430),
            ("hll", 0.518),
            ("rusanov", 0.518),
        ):
            got = gas.FLUXES[name](*states)[0, 0]
            self.assertAlmostEqual(got, flux, places=3, msg=name)
        self.assertAlmostEqual(0.5177 / 0.3954, 1.31, places=2)
        contact = (0.1 - 1) / (-1.1832 - 0.125 * 1.1832)
        self.assertAlmostEqual(contact, 0.676, places=3)
        density = -1.1832 / (-1.1832 - contact)
        self.assertAlmostEqual(density, 0.636, places=3)
        self.assertAlmostEqual(-1.1832 * (density - 1), 0.430, places=3)

    def test_roe_average(self):
        weight = sqrt(0.125)
        enthalpy = (3.5 + weight * 2.8) / (1 + weight)
        self.assertAlmostEqual(enthalpy, 3.317, places=3)
        self.assertAlmostEqual(sqrt(0.4 * enthalpy), 1.152, places=3)


class SchemeTests(unittest.TestCase):
    def test_blast_wave_peaks(self):
        problem = gas.PROBLEMS["toro3"]
        for solver, peak in (("hllc", 4.4), ("rusanov", 3.7)):
            _, U, _ = gas.solve(problem, solver, 100)
            self.assertAlmostEqual(U[0].max(), peak, delta=0.06)

    def test_errors_on_the_finest_grid(self):
        problem = gas.PROBLEMS["sod"]
        error = {s: gas.l1_density_error(problem, s, 1600) for s in gas.SOLVERS}
        self.assertAlmostEqual(1e3 * error.pop("rusanov"), 4.2, delta=0.05)
        self.assertAlmostEqual(1e3 * min(error.values()), 2.3, delta=0.05)
        self.assertAlmostEqual(1e3 * max(error.values()), 2.6, delta=0.05)

    def test_second_order(self):
        simulation = sod.SodSimulation(n_cells=200)
        simulation.advance(200)
        errors = simulation.l1_errors()
        self.assertAlmostEqual(errors["godunov"], 0.0115, places=4)
        self.assertAlmostEqual(errors["muscl"], 0.0031, places=4)
        for scheme, cells in (("godunov", 15), ("muscl", 5)):
            rho = simulation.fields(scheme)[0]
            # Cells between 10% and 90% of the density jump at the contact.
            share = (rho[120:160] - 0.2656) / (0.4263 - 0.2656)
            self.assertEqual(np.sum((share > 0.1) & (share < 0.9)), cells, scheme)


if __name__ == "__main__":
    unittest.main()
