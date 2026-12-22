"""Every number quoted in notes/numerical/lattice_boltzmann/from_newton_to_nse.md."""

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


gas = load("algorithms/kinetic_gas_relaxation")


def beams(rho, xi):
    """Density, velocity, pressure and energy flux of a gas made of beams."""
    rho, xi = np.array(rho), np.array(xi)
    u = np.sum(rho * xi) / rho.sum()
    v = xi - u
    return rho.sum(), u, np.sum(rho * v**2), 0.5 * np.sum(rho * v**3)


class NewtonTests(unittest.TestCase):
    def test_counting(self):
        n = gas.number_density()
        self.assertAlmostEqual(n / 1e25, 2.50, places=2)
        self.assertAlmostEqual(n * 1e-9 / 1e16, 2.5, places=1)
        self.assertAlmostEqual(n * 1e-15 / 1e10, 2.5, places=1)
        self.assertAlmostEqual(1e6 / np.sqrt(n * 1e-15), 6, delta=0.5)
        self.assertAlmostEqual(n * 1e-24, 25, delta=0.5)
        self.assertAlmostEqual(1 / np.sqrt(n * 1e-24), 0.20, delta=0.005)
        self.assertAlmostEqual(1e-6 / gas.mean_free_path(), 15, delta=0.5)
        self.assertGreater(1e-5 / gas.mean_free_path(), 100)

    def test_spacing(self):
        spacing = gas.number_density() ** (-1 / 3)
        self.assertAlmostEqual(spacing * 1e9, 3.4, delta=0.05)
        self.assertAlmostEqual(spacing / gas.DIAMETER, 9, delta=0.5)
        self.assertAlmostEqual(gas.mean_free_path() / spacing, 20, delta=1)
        self.assertAlmostEqual(np.sqrt(296.8 * 300), 298, delta=0.5)

    def test_two_beams(self):
        np.testing.assert_allclose(
            beams([0.6, 0.4], [300, -200]), [1.0, 100, 60_000, -3.0e6]
        )

    def test_vacuum_exercise(self):
        n = gas.number_density(0.1, 293)
        self.assertAlmostEqual(n / 1e19, 2.47, places=2)
        self.assertAlmostEqual(n * 1e-15 / 1e4, 2.5, places=1)
        self.assertAlmostEqual(100 / np.sqrt(n * 1e-15), 0.6, delta=0.05)
        path = gas.mean_free_path(0.1, 293)
        self.assertAlmostEqual(path * 100, 6.7, delta=0.06)
        self.assertAlmostEqual(path / 0.3, 0.22, delta=0.005)

    def test_three_beams_exercise(self):
        rho, u, p, flux = beams([0.5, 1.0, 0.5], [-400, 0, 400])
        np.testing.assert_allclose([rho, u, p, flux], [2, 0, 160_000, 0])
        self.assertAlmostEqual(p / (rho * 296.8), 270, delta=0.5)


if __name__ == "__main__":
    unittest.main()
