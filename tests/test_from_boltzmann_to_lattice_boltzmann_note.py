"""Every number quoted in notes/numerical/lattice_boltzmann/from_boltzmann_to_lattice_boltzmann.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lattices = load("plots/lattice_velocity_sets")
decay = load("algorithms/lbm_taylor_green_decay")


class QuadratureTests(unittest.TestCase):
    def test_three_point_rule(self):
        points, weights = (
            np.array([0, 3**0.5, -(3**0.5)]),
            np.array([2 / 3, 1 / 6, 1 / 6]),
        )
        for degree, moment in ((0, 1), (1, 0), (2, 1), (3, 0), (4, 3), (5, 0), (6, 9)):
            self.assertAlmostEqual(np.sum(weights * points**degree), moment)

    def test_three_velocity_check(self):
        f = lattices.d1q3_equilibrium(0.1)
        np.testing.assert_allclose(f, [0.6567, 0.2217, 0.1217], atol=5e-5)
        self.assertAlmostEqual(f[1] - f[2], 0.1)
        self.assertAlmostEqual(f[1] + f[2], 1 / 3 + 0.01)

    def test_rest_population_vanishes(self):
        self.assertAlmostEqual(np.sqrt(2), 1.41, places=2)
        self.assertAlmostEqual(lattices.d1q3_equilibrium(np.sqrt(2 / 3))[0], 0)

    def test_fourth_order_sums(self):
        c, w = np.array(lattices.D2Q9_VELOCITIES), np.array(lattices.D2Q9_WEIGHTS)
        self.assertAlmostEqual(np.sum(w * c[:, 0] ** 4), 1 / 3)
        self.assertAlmostEqual(np.sum(w * c[:, 0] ** 2 * c[:, 1] ** 2), 1 / 9)


class ViscosityTests(unittest.TestCase):
    def test_directions(self):
        for direction in decay.WAVE_DIRECTIONS:
            nine = decay.shear_wave_viscosity(direction)
            self.assertAlmostEqual(nine, 1, delta=0.0135)
        self.assertAlmostEqual(decay.d2q5_viscosity(np.pi / 4), 1.5)
        self.assertAlmostEqual(decay.d2q5_viscosity(0), 0)

    def test_half_step(self):
        for tau0, exact, lattice in ((1, 0.368, 0.333), (0.1, 0.00005, -0.667)):
            self.assertAlmostEqual(np.exp(-1 / tau0), exact, delta=5e-4)
            self.assertAlmostEqual(1 - 1 / (tau0 + 0.5), lattice, places=3)
        self.assertAlmostEqual(0.6 / 0.1, 6)

    def test_measured_error(self):
        for tau, error in ((1.0, 0.003), (2.0, 0.029)):
            measured = decay.measured_viscosity(32, tau) / decay.viscosity(tau) - 1
            self.assertAlmostEqual(measured, error, delta=5e-4)

    def test_exercises(self):
        self.assertAlmostEqual(10 / np.sqrt(3), 5.77, places=2)
        self.assertAlmostEqual(10 * np.sqrt(2), 14.14, places=2)
        self.assertAlmostEqual(5e-5 / 0.01, 0.005)


if __name__ == "__main__":
    unittest.main()
