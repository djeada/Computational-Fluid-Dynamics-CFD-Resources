"""Every number quoted in the note on numerical stability."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    path = SCRIPTS / name / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


vn = load("algorithms/von_neumann_amplification")


def ftcs(u, r, steps):
    for _ in range(steps):
        u = u + r * (np.roll(u, -1) - 2 * u + np.roll(u, 1))
    return u


def upwind_size(cells, c):
    return abs(vn.advection_amplification("Upwind", 2 * np.pi / cells, c))


class ScriptTests(unittest.TestCase):
    def test_round_off_grows_as_predicted(self):
        _, stable = vn.round_off_growth(0.45)
        _, unstable = vn.round_off_growth(0.55)
        self.assertLess(stable[-1], 1e-13)
        self.assertGreater(unstable[-1], 0.1)
        rate = (unstable[-1] / unstable[-51]) ** (1 / 50)
        self.assertAlmostEqual(rate, 1.2, places=2)

    def test_march_agrees_with_amplification_factor(self):
        x = vn.cell_centres()
        u = np.sin(2 * np.pi * 5 * x)
        out, _ = vn.march_advection(u, "Upwind", 0.8, 125)
        self.assertAlmostEqual(np.max(np.abs(out)), upwind_size(20, 0.8) ** 125, 2)


class NoteNumberTests(unittest.TestCase):
    def test_spike_table(self):
        spike = np.array([0.0, 0, 1, 0, 0])
        for r, steps, values in (
            (0.25, 1, [0, 0.25, 0.5, 0.25, 0]), (0.6, 1, [0, 0.6, -0.2, 0.6, 0]),
            (0.25, 2, [0.0625, 0.25, 0.375, 0.25, 0.0625]),
            (0.6, 2, [0.36, -0.24, 0.76, -0.24, 0.36]),
        ):  # fmt: skip
            np.testing.assert_allclose(ftcs(spike, r, steps), values, atol=1e-12)

    def test_factors(self):
        self.assertAlmostEqual(vn.diffusion_amplification("FTCS", np.pi, 0.6), -1.4)
        self.assertAlmostEqual(vn.diffusion_amplification("FTCS", np.pi, 0.55), -1.2)
        self.assertAlmostEqual(vn.diffusion_amplification("FTCS", np.pi, 0.45), -0.8)
        self.assertGreater(1.2**200, 6e15)
        self.assertAlmostEqual(vn.diffusion_amplification("BTCS", np.pi, 5), 0.048, 3)
        cn = vn.diffusion_amplification("Crank-Nicolson", np.pi, 5)
        self.assertAlmostEqual(cn, -0.82, places=2)
        self.assertAlmostEqual(upwind_size(10, 0.8), 0.969, places=3)
        self.assertAlmostEqual(upwind_size(10, 0.8) ** 125, 0.019, places=3)
        self.assertAlmostEqual(upwind_size(50, 0.8) ** 125, 0.85, places=2)
        ftcs_size = abs(vn.advection_amplification("FTCS", np.pi / 2, 0.8))
        self.assertAlmostEqual(ftcs_size, 1.28, places=2)
        self.assertAlmostEqual((1 + 2 * 5 * 6) ** -0.5, 0.13, places=2)

    def test_numerical_viscosity(self):
        nu = vn.numerical_viscosity_upwind(30.0, 0.01, 0.5)
        self.assertAlmostEqual(nu, 0.075)
        self.assertAlmostEqual(nu / 1.5e-5, 5000)
        self.assertAlmostEqual(30 * 4 / nu, 1600)
        self.assertAlmostEqual(30 * 4 / 1.5e-5, 8e6)

    def test_time_steps(self):
        micro = 1e6
        self.assertAlmostEqual(micro * 1e-3 / 370, 2.7, places=1)
        across = 2e-5 / 340
        self.assertAlmostEqual(micro * across, 0.06, places=2)
        self.assertAlmostEqual(micro * 0.5 * 2e-5**2 / 1.5e-5, 13, delta=0.4)
        self.assertAlmostEqual(1e-6 / across, 17, delta=0.1)
        self.assertAlmostEqual(micro * 1e-3 / 30, 33, delta=0.4)

    def test_exercises(self):
        self.assertAlmostEqual(0.01 / (1e-3 / 340), 3400)
        self.assertAlmostEqual(0.5 * 1e-6 / 1.5e-5, 0.033, places=3)
        self.assertAlmostEqual(1e6 * 2 * 1.5e-5 / 340, 0.088, places=3)
        self.assertAlmostEqual(16 * np.log(10) / np.log(1.4), 109.5, places=1)
        self.assertAlmostEqual(16 * np.log(10) / np.log(1.04), 939.3, places=1)
        u = np.array([0.0, 0, 1, 0, 0])
        u = vn.advection_step(vn.advection_step(u, "Upwind", 0.5), "Upwind", 0.5)
        np.testing.assert_allclose(u, [0, 0, 0.25, 0.5, 0.25])
        x = np.arange(5)
        self.assertAlmostEqual(np.sum(u * x**2) - np.sum(u * x) ** 2, 0.5)
        self.assertAlmostEqual(upwind_size(20, 0.5) ** 2, 0.97553, places=5)
        self.assertAlmostEqual(upwind_size(20, 0.5) ** 400, 0.007, places=3)
        s = 0.7
        g = -1j * s + np.sqrt(1 - s**2)
        self.assertAlmostEqual(abs(g), 1)
        self.assertAlmostEqual(g**2, 1 - 2j * s * g)


if __name__ == "__main__":
    unittest.main()
