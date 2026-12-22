"""Every number quoted in notes/numerical/lattice_boltzmann/intro.md."""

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
channel = load("algorithms/lbm_poiseuille_validation")
limits = load("algorithms/lattice_boltzmann_limits")


C, W = limits.VELOCITIES, limits.WEIGHTS


class NodeTests(unittest.TestCase):
    def test_example_node(self):
        f = np.array([0.40, 0.12, 0.10, 0.08, 0.10, 0.03, 0.02, 0.02, 0.03])
        rho, ux, uy = limits.moments(f[:, None, None])
        self.assertAlmostEqual(rho[0, 0], 0.90)
        self.assertAlmostEqual(ux[0, 0], 0.067, places=3)
        self.assertAlmostEqual(uy[0, 0], 0)
        feq = limits.equilibrium(rho, ux, uy)[:, 0, 0]
        quoted = [
            0.3973,
            0.1213,
            0.0993,
            0.0813,
            0.0993,
            0.0303,
            0.0203,
            0.0203,
            0.0303,
        ]
        np.testing.assert_allclose(feq, quoted, atol=5.1e-5)
        after = f - (f - feq) / 0.8
        np.testing.assert_allclose(after[:2], [0.3967, 0.1217], atol=5e-5)
        self.assertAlmostEqual(after.sum(), 0.90)
        np.testing.assert_allclose(C.T @ after, [0.06, 0], atol=1e-14)
        self.assertAlmostEqual((0.8 - 0.5) / 3, 0.1)

    def test_exercise_node(self):
        f = np.array([0.44, 0.10, 0.12, 0.12, 0.10, 0.03, 0.03, 0.03, 0.03])
        self.assertAlmostEqual(f.sum(), 1)
        np.testing.assert_allclose(C.T @ f, [-0.02, 0.02], atol=1e-14)
        self.assertAlmostEqual(np.hypot(0.02, 0.02), 0.028, places=3)

    def test_startup_errors(self):
        force, startup = channel.simulate_startup()
        y = channel.node_positions(channel.STARTUP_WIDTH)
        for step, u in startup.items():
            exact = channel.exact_startup(
                y, channel.STARTUP_WIDTH, channel.STARTUP_TAU, force, step
            )
            self.assertLess(np.abs(u - exact).max() / channel.U_MAX, 0.00205)
        self.assertEqual(channel.STARTUP_WIDTH, 16)


class GasTests(unittest.TestCase):
    def test_molecular_numbers(self):
        path = gas.mean_free_path()
        self.assertAlmostEqual(path * 1e9, 66, delta=0.5)
        speed = np.sqrt(8 * 296.8 * 293.15 / np.pi)
        self.assertAlmostEqual(speed, 471, delta=0.5)
        self.assertAlmostEqual(path / speed * 1e10, 1.4, delta=0.05)
        self.assertAlmostEqual(path / 5e-3 * 1e5, 1.3, delta=0.05)
        self.assertAlmostEqual(path / 1e-6, 0.066, places=3)
        self.assertGreater(path / 5e-9, 10)

    def test_choices(self):
        self.assertAlmostEqual(0.1 * np.sqrt(3), 0.17, delta=0.005)
        self.assertAlmostEqual(3 * 0.1**2, 0.03)
        self.assertAlmostEqual(20e-3 / 12e-6, 1700, delta=40)

    def test_effective_mean_free_path(self):
        nu = 0.06 * 60 / 700
        self.assertAlmostEqual(nu, 0.00514, places=5)
        mach = 0.06 * np.sqrt(3)
        self.assertAlmostEqual(mach, 0.104, places=3)
        self.assertAlmostEqual(mach / 700 * 1e4, 1.5, delta=0.05)
        self.assertAlmostEqual(nu * np.sqrt(3), 0.0089, places=4)


if __name__ == "__main__":
    unittest.main()
