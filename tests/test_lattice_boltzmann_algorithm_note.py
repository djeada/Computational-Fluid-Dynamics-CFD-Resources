"""Every number quoted in notes/numerical/lattice_boltzmann/lattice_boltzmann_algorithm.md."""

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


channel = load("algorithms/lbm_poiseuille_validation")
limits = load("algorithms/lattice_boltzmann_limits")


def ring_equilibrium(rho, u):
    return np.array(
        [
            2 / 3 * rho * (1 - 1.5 * u**2),
            rho / 6 * (1 + 3 * u + 3 * u**2),
            rho / 6 * (1 - 3 * u + 3 * u**2),
        ]
    )


class HandExampleTests(unittest.TestCase):
    def test_ring(self):
        rho, u = np.array([1, 1, 1.2, 1, 1]), np.zeros(5)
        densities = []
        for _ in range(2):
            f = ring_equilibrium(rho, u)
            f = np.array([f[0], np.roll(f[1], 1), np.roll(f[2], -1)])
            rho = f.sum(axis=0)
            u = (f[1] - f[2]) / rho
            densities.append((rho, u))
        np.testing.assert_allclose(
            densities[0][0], [1, 1.0333, 1.1333, 1.0333, 1], atol=5e-5
        )
        self.assertAlmostEqual(densities[0][1][3], 0.0323, places=4)
        np.testing.assert_allclose(
            densities[1][0], [1.0228, 1.0434, 1.0677, 1.0434, 1.0228], atol=5e-5
        )
        self.assertAlmostEqual(densities[1][0].sum(), 5.2)
        at_four = ring_equilibrium(densities[0][0][3], densities[0][1][3])
        np.testing.assert_allclose(at_four, [0.6878, 0.1894, 0.1561], atol=5e-5)

    def test_wall(self):
        c = limits.VELOCITIES
        out = {4: 0.10, 7: 0.02, 8: 0.03}
        before = sum(f * c[i] for i, f in out.items())
        after = sum(f * c[limits.OPPOSITE[i]] for i, f in out.items())
        np.testing.assert_allclose(before, [0.01, -0.15])
        np.testing.assert_allclose(before - after, [0.02, -0.30])
        self.assertAlmostEqual(0.9 / 3, 0.30)
        self.assertAlmostEqual(6 / 36 * 0.1, 0.0167, places=4)

    def test_inlet(self):
        f0, f2, f4, f3, f6, f7, u = 0.40, 0.10, 0.10, 0.08, 0.02, 0.02, 0.1
        rho = (f0 + f2 + f4 + 2 * (f3 + f6 + f7)) / (1 - u)
        self.assertAlmostEqual(rho, 0.9333, places=4)
        f1 = f3 + 2 / 3 * rho * u
        f5 = f8 = f7 + rho * u / 6
        np.testing.assert_allclose([f1, f5], [0.1422, 0.0356], atol=5e-5)
        self.assertAlmostEqual(f1 + f5 + f8, 0.2133, places=4)
        self.assertAlmostEqual(f1 + f5 + f8 - 0.12, rho * u)

    def test_box_exercise(self):
        self.assertAlmostEqual(0.8 + 0.2 + 1 / 6, 1.1667, places=4)
        self.assertAlmostEqual(1.2 * (2 / 3 + 1 / 6) + 1 / 6 + 1 + 1 / 30 + 3, 5.2)


class ChannelTests(unittest.TestCase):
    def test_profile_errors(self):
        for tau, error in ((0.6, 0.020), (1.0, 0.007), (2.0, 0.24)):
            _, u, exact, _ = channel.simulate_channel(8, tau)
            measured = channel.relative_l2_error(u, exact)
            self.assertAlmostEqual(measured, error, delta=0.005)

    def test_two_relaxation_times(self):
        tau_minus = channel.tau_minus_for(2.0)
        self.assertAlmostEqual(tau_minus, 0.625)
        _, u, exact, _ = channel.simulate_channel(8, 2.0, tau_minus=tau_minus)
        self.assertLess(channel.relative_l2_error(u, exact), 1e-10)
        self.assertAlmostEqual(0.5 + np.sqrt(3 / 16), 0.933, places=3)

    def test_low_viscosity_exercise(self):
        factor = 1 - 1 / 0.503
        self.assertAlmostEqual(factor, -0.98807, places=5)
        self.assertAlmostEqual(np.log(0.01) / np.log(-factor), 384, delta=0.5)
        self.assertAlmostEqual(channel.tau_minus_for(0.503), 63, places=6)


class ShearLayerTests(unittest.TestCase):
    def test_bgk_fails_and_regularised_survives(self):
        tau = 0.5 + 3 * limits.LAYER_SPEED * limits.LAYER_SIZE / limits.LAYER_RE
        self.assertAlmostEqual(tau, 0.5005, places=4)
        self.assertAlmostEqual(1 - 1 / tau, -0.998, places=3)
        times, energy, _ = limits.shear_layer(False)
        self.assertAlmostEqual(times[-1], 0.65, places=2)
        self.assertGreater(energy[-1], energy[0])
        times, energy, _ = limits.shear_layer(True)
        self.assertAlmostEqual(times[-1], 2.0, places=2)
        self.assertTrue(np.all(np.diff(energy) < 0))
        np.testing.assert_allclose(energy[[0, -1]], [0.476, 0.464], atol=5e-4)

    def test_collision_keeps_viscosity(self):
        n, tau = 32, 0.8
        k = 2 * np.pi / n
        x = np.arange(n)[:, None] * np.ones(n)
        uy = 0.01 * np.sin(k * x)
        start = limits.equilibrium(np.ones((n, n)), 0 * uy, uy)
        speeds = []
        for steps in (100, 200):
            f = limits.advance(start, tau, steps, regularised=True)
            speeds.append(np.abs(limits.moments(f)[2]).max())
        nu = np.log(speeds[0] / speeds[1]) / (100 * k**2)
        self.assertAlmostEqual(nu, 0.1, delta=0.001)


if __name__ == "__main__":
    unittest.main()
