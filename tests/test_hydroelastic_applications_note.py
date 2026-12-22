"""Numbers quoted in the note on hydroelastic applications."""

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


he = load("plots/fluid_loading_hydroelastic")
fs = load("algorithms/fluid_loading_partitioned_fsi")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_plate_and_module(self):
        m, added = 7850 * 0.5 * 0.02, 1000 * np.pi * 0.5**2 / 4
        self.near(
            [m, added, np.sqrt(m / (m + added))], [78.5, 196, 0.53], [0.05, 0.5, 0.005]
        )
        added = 0.68 * 1025 * 18
        self.near(added, 12500, 50)
        period = [2 * np.pi * np.sqrt(m / 5e5) for m in (15000 + added, 15000)]
        self.near(period, [1.47, 1.09], 0.005)

    def test_hull(self):
        dry = he.free_beam_frequency(333e3)
        wet = he.free_beam_frequency(783e3)
        self.near([dry, wet], [0.613, 0.400], 5e-4)
        self.near([60 * dry, 60 * wet], [37, 24], 0.5)
        t = np.linspace(3, 10, 70001)
        meet = he.encounter_frequency(t, 12.0)
        period = [np.interp(-f, -meet, t) for f in (wet, dry)]
        self.near(period, [5.8, 4.4], 0.05)
        self.near(9.81 * period[0] ** 2 / (2 * np.pi), 53, 0.5)
        self.near(12 * 3.6 / 1.852, 23, 0.4)

    def test_whipping(self):
        t = np.linspace(9.5, 40, 20000)
        s, w = t - 9.5, 2 * np.pi * 0.4
        total = np.sin(2 * np.pi * t / 11) + 0.45 * np.exp(-0.015 * w * s) * np.sin(
            w * s
        )
        self.near(total.max(), 1.25, 0.08)

    def test_pipe(self):
        ei = 210e9 * np.pi * (0.15**4 - 0.13**4) / 64
        water = 1000 * np.pi * 0.13**2 / 4
        critical = np.pi / 6 * np.sqrt(ei / water)
        self.near([ei / 1e6, water, critical], [2.27, 13.3, 217], [0.005, 0.05, 0.6])
        self.assertLess(1 - np.sqrt(1 - (5 / critical) ** 2), 1e-3)
        values = he.pipe_eigenvalues(np.pi * 0.999, 0.4, "held")
        self.assertLess(values.real.max(), 1e-6)
        self.assertGreater(
            he.pipe_eigenvalues(np.pi * 1.01, 0.4, "held").real.max(), 0.1
        )

    def test_hose(self):
        h = he.hose_properties()
        hanging = he.flutter_speed(h["beta"], h["gravity"]) * h["scale"]
        self.near([hanging, he.flutter_speed(h["beta"]) * h["scale"]], [9.1, 6.0], 0.05)

    def test_gap_and_tank(self):
        self.near([he.confined_added_mass(r) for r in (1.4, 1.1)], [3.1, 10.5], 0.05)
        periods = [
            he.sloshing_period(10.0),
            he.sloshing_period(20.0),
            he.sloshing_period(10.0, 20.0),
        ]
        self.near(periods, [8.8, 7.5, 5.3], 0.05)

    def test_wet_modes(self):
        ratios = fs.wet_dry_ratio(fs.RHO_WATER)[0]
        self.near([ratios[0], ratios[9]], [0.35, 0.84], 0.005)

    def test_exercises(self):
        added, inside = 1025 * np.pi * 0.25**2, 1025 * np.pi * 0.24**2
        self.near([added, inside], [201, 185], 0.6)
        ratio = np.sqrt([150 / (150 + added), 150 / (150 + added + inside)])
        self.near(ratio, [0.653, 0.529], 6e-4)
        w = np.roots([6 / 9.81, 1, -2 * np.pi * 0.4]).max()
        self.near(
            [w, 2 * np.pi / w, 2 * np.pi * 9.81 / w**2],
            [1.368, 4.6, 33],
            [6e-4, 0.05, 0.5],
        )
        self.near(np.pi / 10 * np.sqrt(2.27e6 / 13.3), 130, 0.5)
        b = np.linspace(1e3, 1e6, 100000)
        p = 0.5 * b * 5e5**2 / (2e5 + b) ** 2
        self.near([b[p.argmax()] / 1e5, p.max() / 1e3], [2, 156], [0.01, 0.5])
        k = 4 * np.pi**2 * np.array([27546, 15000]) / 1e6
        self.near(k, [1.09, 0.59], 0.005)
        self.near(np.sqrt(27546 / 15000), 1.36, 0.006)


if __name__ == "__main__":
    unittest.main()
