"""Every number quoted in notes/numerical/lattice_boltzmann/practical_lbm.md."""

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


limits = load("algorithms/lattice_boltzmann_limits")


class ConversionTests(unittest.TestCase):
    def test_worked_example(self):
        dx, u_lb = 0.01 / 40, 0.05
        dt = u_lb * dx / 0.15
        self.assertAlmostEqual(0.15 * 0.01 / 1.5e-5, 100)
        self.assertAlmostEqual(u_lb * np.sqrt(3), 0.087, places=3)
        self.assertAlmostEqual(0.5 + 3 * u_lb * 40 / 100, 0.56)
        self.assertAlmostEqual(dt * 1e5, 8.33, places=2)
        self.assertAlmostEqual(1.5e-5 * dt / dx**2, 0.02)
        self.assertAlmostEqual(1 / dt, 12_000)
        shedding = 0.164 * 0.15 / 0.01
        self.assertAlmostEqual(shedding, 2.46)
        self.assertAlmostEqual(1 / (shedding * dt), 4900, delta=30)
        self.assertAlmostEqual(10 * 4878 * 480_000 / 1e10, 2.4, delta=0.07)
        self.assertAlmostEqual(1e-3 * 1.2 * 3**2, 0.011, places=3)
        self.assertAlmostEqual(343 / (3 / np.sqrt(3)), 200, delta=3)

    def test_other_settings(self):
        self.assertAlmostEqual(0.5 + 3 * 0.05 * 40 / 1000, 0.506)
        self.assertAlmostEqual(0.5 + 3 * 0.10 * 40 / 1000, 0.512)
        self.assertAlmostEqual(0.5 + 3 * 0.06 * 60 / 700, 0.515, places=3)
        self.assertAlmostEqual(0.5 + 3 * 0.05 * 80 / 100, 0.62)
        self.assertAlmostEqual(0.15 / (0.05 * 0.01 / 80), 24_000)
        self.assertAlmostEqual(0.15 / (0.025 * 0.01 / 80), 48_000)

    def test_cost(self):
        self.assertAlmostEqual(480_000 * 144 / 1e6, 69, delta=0.5)
        self.assertAlmostEqual(512**3 * 304 / 1e9, 41, delta=0.5)
        self.assertAlmostEqual(1e11 / (16 * 19) / 1e6, 330, delta=2)
        self.assertAlmostEqual(1e12 / (16 * 19) / 1e6, 3300, delta=15)
        self.assertAlmostEqual(480_000 * 49_000 / 9e6 / 60, 44, delta=0.5)

    def test_water_exercise(self):
        self.assertAlmostEqual(0.02 * 0.005 / 1e-6, 100)
        self.assertAlmostEqual(100 * 0.3 / 3 / 0.05, 200)
        dt = 0.05 * 0.005 / 200 / 0.02
        self.assertAlmostEqual(dt * 1e5, 6.25)
        self.assertAlmostEqual(10 / dt, 160_000)
        self.assertAlmostEqual(100 * 0.06 / 3 / 0.05, 40)

    def test_extrapolation_exercise(self):
        self.assertAlmostEqual(-0.2141 + (-0.2141 + 0.2145) / 3, -0.2140, places=4)
        self.assertAlmostEqual(-0.2060 + (-0.2060 + 0.1991), -0.2129)


class RunTests(unittest.TestCase):
    def test_cavity_table(self):
        values = {}
        for n, speed, low in (
            (16, 0.208, -0.2153),
            (24, 0.139, -0.2145),
            (32, 0.104, -0.2142),
        ):
            y, u, _ = limits.cavity(n)
            values[n] = limits.minimum(y, u)[0]
            self.assertAlmostEqual(values[n], low, delta=6e-5)
            self.assertAlmostEqual(100 * 0.1 / 3 / n, speed, places=3)

    def test_corner_links_make_it_first_order(self):
        """The careless rule: -0.1991 at N = 24, and an error that falls like 1/N."""
        errors = {}
        for moving in (False, True):
            lows = [
                limits.minimum(*limits.cavity(n, moving_corners=moving)[:2])[0]
                for n in (16, 32)
            ]
            errors[moving] = np.abs(np.array(lows) + 0.2140)
        self.assertLess(errors[True][0] / errors[True][1], 2.1)
        self.assertGreater(errors[False][0] / errors[False][1], 3.5)
        self.assertGreater(errors[True][1], 30 * errors[False][1])

    def test_listing(self):
        """The program printed in the note, on a smaller lattice."""
        note = ROOT / "notes/numerical/lattice_boltzmann/practical_lbm.md"
        code = note.read_text().split("```python\n")[1].split("```")[0]
        self.assertIn("lid[1:-1, -1] = True", code)
        code = code.replace("N, U, Re = 64", "N, U, Re = 32").replace("20000", "8000")
        scope = {"print": lambda *args: None}
        exec(code, scope)
        self.assertAlmostEqual(scope["u_centre"].min(), -0.2140, places=4)

    def test_mach_plateau(self):
        coarse, fine = (
            [limits.vortex_error(n, u) for u in (0.01, 0.32)] for n in (32, 64)
        )
        self.assertAlmostEqual(coarse[0] * 1e3, 6.2, places=1)
        self.assertAlmostEqual(fine[0] * 1e3, 1.5, places=1)
        self.assertGreater(min(coarse[1], fine[1]), 0.03)


if __name__ == "__main__":
    unittest.main()
