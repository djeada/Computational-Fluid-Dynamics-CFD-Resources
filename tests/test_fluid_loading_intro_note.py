"""Numbers quoted in the introduction to fluid loading."""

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


ot = load("plots/fluid_loading_offshore_turbine")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_rotor(self):
        self.near(0.5 * 1.225 * 11**2, 74.1, 0.05)
        self.near(np.pi * 126**2 / 4, 12470, 5)
        thrust = ot.rotor_thrust(11.0, 0.8)
        self.near([thrust / 1e6, thrust * 120 / 1e6], [0.74, 89], [0.005, 0.5])
        self.near((45 / 11) ** 2, 17, 0.5)

    def test_two_days(self):
        day, storm = (ot.seabed_loads(ot.CASES[c]) for c in ("operation", "storm"))
        self.near(
            [day["waves"][0] / 1e6, day["waves"][1] / 1e6], [0.57, 12], [0.005, 0.5]
        )
        self.near(storm["rotor"][0] / day["rotor"][0], 1 / 3, 0.03)
        self.near(sum(m for _, m in day.values()) / 1e6, 103, 0.5)
        self.near(sum(m for _, m in storm.values()) / 1e6, 99, 0.5)

    def test_line_loads_and_static_pressure(self):
        self.near(ot.tower_load(np.array([90.0]), 45.0) / 1e3, 4.3, 0.05)
        k = ot.wave_number(2 * np.pi / 12, 30.0)
        self.assertLess(k, 0.04)
        phase = np.linspace(-np.pi, np.pi, 1441)
        omega = 2 * np.pi / 12
        shape = 1 / np.tanh(k * 30)
        u, a = 6 * omega * shape, 6 * omega**2 * shape
        drag = (
            0.5 * 1025 * 6 * ot.CD_PILE * u**2 * np.abs(np.cos(phase)) * np.cos(phase)
        )
        inertia = -1025 * ot.CM_PILE * np.pi * 9 * a * np.sin(phase)
        self.near((drag + inertia).max() / 1e3, 121, 0.5)
        self.near(1025 * 9.81 * 30 / 1e3, 302, 0.5)

    def test_frequencies(self):
        def amplify(f, zeta=0.01, f1=0.28):
            r = f / f1
            return 1 / np.hypot(1 - r**2, 2 * zeta * r)

        self.near([amplify(1 / 12), amplify(1 / 6)], [1.10, 1.55], 0.005)
        self.near(np.array(ot.ROTOR_RPM) / 60, [0.12, 0.20], 0.006)
        self.near(0.2 * 7 / 5, 0.28, 1e-12)
        # Exercise 2
        self.near([amplify(0.2, 0.02, 1.8), amplify(1.6, 0.02, 1.8)], [1.01, 4.7], 0.05)
        self.near([1 - (8 / 9) ** 2, 0.04 * 8 / 9], [0.210, 0.0356], 5e-4)

    def test_tube_in_a_river(self):
        self.near(2 * 0.1 / 1e-6, 2e5, 1)
        self.near([0.2 * 2 / 0.1, 2 / (5 * 0.1)], [4, 4], 1e-9)
        displaced = 1000 * np.pi * 0.1**2 / 4
        self.near([16 / displaced, displaced / 16], [2.0, 0.5], 0.05)

    def test_model_scale(self):
        self.near([50**0.5, 50**1.5], [7.1, 354], [0.05, 0.5])
        # Exercise 3
        self.near(12 / 50**0.5, 1.70, 0.005)
        self.near(8 * 1.025 * 50**3 / 1e6, 1.03, 0.0051)

    def test_exercises(self):
        q = 0.5 * 1.225 * 40**2
        self.near(
            [q, q * 1.2 * 6 / 1e3, q * 1.2 * 6 * 5 / 1e3], [980, 7.06, 35.3], 0.05
        )
        self.near(0.6 / (0.4 * 0.3), 5.0, 1e-9)
        self.near(150 / (1025 * np.pi * 0.09 / 4), 2.07, 0.005)
        self.near(ot.rotor_thrust(11.0, 0.8) * 135 / 1e6, 100, 0.5)
        self.near(0.28 * (120 / 135) ** 2, 0.22, 0.005)


if __name__ == "__main__":
    unittest.main()
