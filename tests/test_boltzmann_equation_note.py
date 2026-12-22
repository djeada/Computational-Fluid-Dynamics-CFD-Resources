"""Every number quoted in notes/numerical/lattice_boltzmann/boltzmann_equation.md."""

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


class BoltzmannTests(unittest.TestCase):
    def test_collision_experiment(self):
        times, h, anisotropy, energy, _ = gas.relax()
        self.assertAlmostEqual(h[0], -1.44, places=2)
        self.assertAlmostEqual(h[-1], -2.37, places=2)
        self.assertLess(np.ptp(energy), 1e-12)
        keep = times <= 4
        rate = -np.polyfit(times[keep], np.log(anisotropy[keep]), 1)[0]
        self.assertAlmostEqual(1 / rate, 2, delta=0.1)

    def test_air(self):
        tau = 1.8e-5 / 101325
        self.assertAlmostEqual(tau * 1e10, 1.8, places=1)
        self.assertAlmostEqual(tau * 1e4 * 1e6, 1.8, places=1)

    def test_shear_stress(self):
        s = np.linspace(-8, 8, 401)
        vx, vy = np.meshgrid(s, s, indexing="ij")
        f = gas.sheared_distribution(vx, vy, 0.3)
        self.assertAlmostEqual(np.sum(f * vx * vy) * (s[1] - s[0]) ** 2, -0.3, places=6)

    def test_shear_wave(self):
        for k, excess in ((0.1, 0.01), (0.3, 0.07), (1.0, 0.43)):
            self.assertAlmostEqual(
                1 / (gas.shear_wave_rate(k) / k**2) - 1, excess, delta=0.005
            )
        self.assertAlmostEqual(gas.shear_wave_rate(1.0), 0.70, places=2)
        self.assertAlmostEqual(gas.three_velocity_rate(1.0), 0.28, delta=0.005)
        self.assertAlmostEqual(gas.K_LIMIT, 1.25, places=2)
        self.assertAlmostEqual(
            gas.shear_wave_rate(0.05) / 0.05**2, 1 - 0.05**2, places=4
        )

    def test_wavelength_exercise(self):
        length = 290 * 1.8e-10
        self.assertAlmostEqual(length * 1e8, 5.2, places=1)
        self.assertAlmostEqual(0.1 / length / 1e6, 1.9, places=1)
        self.assertAlmostEqual(2 * np.pi * length / 0.1 * 1e6, 3.3, places=1)

    def test_collision_exercise(self):
        before = np.array([[3, 1], [-1, 1]])
        after = np.array([[1, 3], [1, -1]])
        np.testing.assert_array_equal(before.sum(0), after.sum(0))
        self.assertEqual(np.sum(before**2), 12)
        self.assertEqual(np.sum(after**2), 12)


if __name__ == "__main__":
    unittest.main()
