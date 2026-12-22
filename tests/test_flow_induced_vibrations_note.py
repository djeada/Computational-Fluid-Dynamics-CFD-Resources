"""Numbers quoted in the note on flow-induced vibrations, and a fixed bug."""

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


vi = load("algorithms/fluid_loading_viv_wake_oscillator")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_chimney_screening(self):
        c = vi.chimney_properties()
        self.near(c["frequency"], [0.505, 3.16], [5e-4, 5e-3])
        self.near(c["critical"], [7.6, 47.4], 0.05)
        self.near([c["wall"] * 1e3, c["scruton"]], [8, 6.8], [0.2, 0.05])
        self.near((c["mass_ratio"] + 1) * 0.01, 0.70, 0.005)
        self.near(7.57 * 3 / 1.5e-5, 1.5e6, 2e4)
        self.near(0.5 * 1.225 * 7.57**2, 35, 0.5)
        self.near(2 * np.pi * 0.01, 0.0628, 5e-5)
        self.near(8 * np.sqrt(np.pi) / 2, 7, 0.1)  # mean of the Weibull wind

    def test_chimney_sway(self):
        speed = np.linspace(7.0, 9.0, 21)
        bare, damped = (vi.chimney_response(speed, z).max() * 1e3 for z in (0.01, 0.03))
        self.near([bare, damped], [227, 87], 2)

    def test_chimney_fatigue(self):
        stress = vi.chimney_base_stress(np.array([0.227, 0.087])) / 1e6
        self.near(stress, [41, 15.9], 0.5)
        self.near(2 * stress, [83, 32], 0.6)
        hours = vi.hours_per_year(7.1, 8.4)
        self.near(hours, 1076, 25)
        cycles = 0.505 * 3600 * 1076
        life = 2e6 * (71 / 82.6) ** 3
        self.near([cycles / 1e6, life / 1e6], [1.96, 1.27], 0.005)
        self.near(12 * life / cycles, 8, 0.4)

    def test_wake_oscillator(self):
        ur = np.linspace(4.0, 6.6, 14)
        a20, f20, _ = vi.response(ur, 20.0, 0.002)
        self.near(vi.lock_in_band(ur, f20), [4.4, 6.0], 0.01)
        self.near(vi.response(np.array([5.8]), 2.0, 3e-4)[0], 0.24, 0.005)

    def test_frequency_does_not_depend_on_the_time_step(self):
        args = (np.array([5.0]), 20.0, 0.002)
        coarse = vi.response(*args, dt=0.08)[1]
        fine = vi.response(*args, dt=0.04)[1]  # was half of it
        self.near(fine / coarse, 1, 0.02)

    def test_van_der_pol_wake(self):
        q = vi.simulate(np.array([5.0]), 2.0, 0.01, coupling=0.0)[2]
        self.near(np.abs(q).max(), 2, 0.02)

    def test_galloping_sign(self):
        # A body moving up sees wind from above: alpha = -v/U. Resolve lift and drag.
        slope, drag, v = -3.0, 1.2, 1e-4
        alpha = -v
        side = slope * alpha * np.cos(alpha) + drag * np.sin(alpha)
        self.near(side / v, -(slope + drag), 1e-6)
        self.assertGreater(side, 0)  # pushes with the motion

    def test_galloping_onset(self):
        def onset(m, zeta, f, d, slope):
            return 4 * m * zeta * 2 * np.pi * f / (1.225 * d * slope)

        self.near(onset(2.5, 0.005, 1, 0.05, 1.8), 2.8, 0.06)
        bar = onset(100, 0.005, 2, 0.5, 2.69)
        self.near([bar, bar / (2 * 0.5)], [15.3, 15], 0.3)
        self.near(0.55 * 15.3 / 12.57, 0.67, 0.005)
        self.near(onset(180e3, 0.015, 0.2, 30, 2.69), 137, 0.5)

    def test_galloping_branch(self):
        r = np.linspace(1e-4, 0.32, 40000)
        speed, _ = vi.galloping_branch(r)
        speed = speed[(speed > 0) & (speed < 4)]
        turn = np.flatnonzero(np.diff(np.sign(np.diff(speed)))) + 1
        self.near(np.sort(speed[turn])[:2], [1.24, 1.84], 0.005)
        ends = vi.gallop(np.array([1.5, 1.5, 2.0]), np.array([0.05, 0.6, 0.6]))
        self.near(ends, [0.15, 0.40, 0.55], 0.01)
        a = np.linspace(0.01, 0.32, 3000)
        zero = a[np.flatnonzero(vi.square_side_force(a) < 0)[0]]
        self.near(np.degrees(np.arctan(zero)), 15, 1.5)

    def test_connors(self):
        x = np.sqrt(1.5 * 2 * np.pi * 0.01 / (1000 * 0.025**2))
        self.near(3 * x * 40 * 0.025, 1.2, 0.05)

    def test_exercises(self):
        self.near(0.2 * 3 / 0.03, 20, 1e-9)
        self.near(
            [13 * 1.5, 14 * 1.5, 20 * 3600], [19.5, 21, 72000], [1e-9, 1e-9, 2001]
        )
        md = 2 * 150 * 2 * np.pi * 0.01
        self.near(
            [md, md / (1025 * 0.09), md / (1.225 * 0.09)],
            [18.85, 0.20, 171],
            [0.005, 0.005, 0.5],
        )
        f = 0.5 / 1.02
        w = 2 * np.pi * f
        zeta = np.sqrt(3 * 0.02 / (8 * 1.02**3))
        self.near(
            [f, w, 400 * w**2 / 1e3, zeta],
            [0.490, 3.08, 3.79, 0.084],
            [5e-4, 5e-3, 6e-3, 5e-4],
        )
        self.near(2 * 400 * w * zeta, 207, 1)
        n = 1e12 / 60**3
        self.near([0.5 * 50 * 3600, n / 1e6, n / 90000], [90000, 4.63, 51], 0.5)
        self.near([1 / 0.8**3, n / 90000 / 0.8**3], [1.95, 100], 0.5)


if __name__ == "__main__":
    unittest.main()
