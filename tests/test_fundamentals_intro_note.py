"""Numbers quoted in the introduction to applied mechanics."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(path):
    spec = importlib.util.spec_from_file_location(
        path.replace("/", "_"), ROOT / "scripts" / path / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


beam = load("plots/fundamentals_free_body_diagram")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_plank(self):
        sag, stress = beam.plank(None)
        self.near(80 * 9.81, 785, 0.5)
        self.near(80 * 9.81 / 2, 392, 0.5)
        self.near(0.30 * 0.05**3 / 12, 3.125e-6, 1e-12)
        self.near([sag, stress / 1e6], [0.030, 6.3], [5e-4, 0.05])
        self.near(0.3 * 0.05**2 / 6, 1.25e-4, 1e-12)
        sudden = beam.plank(0.0)
        self.near(np.divide(sudden, (sag, stress)), 2, 1e-12)
        hop = beam.plank(0.10)
        self.near(hop[0] / sag, 3.75, 6e-3)
        self.near(hop[1] / 1e6, 23.5, 0.06)
        # Energy balance of the hop: W (h + y) = k y^2 / 2.
        w = 80 * 9.81
        self.near(w * (0.1 + hop[0]), w / sag * hop[0] ** 2 / 2, 1e-9)
        self.assertLess(hop[1], beam.PLANK_STRENGTH)
        self.assertGreater(beam.plank(0.11)[1], beam.PLANK_STRENGTH)

    def test_constants(self):
        self.near(6.674e-11 * 5.972e24 / 6.371e6**2, 9.82, 5e-3)
        self.near(0.07e-6 / 1e-3, 7e-5, 1e-9)
        spin = (2 * np.pi / 86164) ** 2 * 6.378e6
        self.assertLess(spin / 9.81, 5e-3)
        self.near(1000 * 1.62 / 1000, 1.6, 0.05)

    def test_exercises(self):
        self.near([25**2 / 80, 1.5 * 25**2 / 80], [7.81, 11.7], [5e-3, 0.05])
        self.near([785 * 3 / 4, 785 / 4], [589, 196], 0.5)
        i = 0.1**4 / 12
        sag = 5 * 1e4 * 6**4 / (384 * 200e9 * i)
        self.near([i * 1e6, sag], [8.33, 0.101], [5e-3, 5e-4])
        self.near(6 / sag, 59, 0.5)
        self.near(45e3 / (0.1**3 / 6) / 1e6, 270, 1e-9)
        self.near([sag * 60, i * sag * 60 * 1e5], [6.1, 5.06], [0.05, 5e-3])
        self.near(0.5 * 60 * 4 + 0.5 * 40 * 9, 300, 1e-9)


if __name__ == "__main__":
    unittest.main()
