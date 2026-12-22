"""Numbers quoted in the note on friction, and the fix for negative pushes."""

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


fr = load("plots/statics_friction_curves")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_law(self):
        self.near(fr.friction_force(np.array([20, 50, 60.0])), [20, 50, 40], 1e-9)

    def test_friction_is_odd_in_the_push(self):
        push = np.linspace(0, 80, 33)
        self.near(fr.friction_force(-push), -fr.friction_force(push), 1e-12)
        self.near(fr.friction_force(-80.0), -40, 1e-9)

    def test_ladder(self):
        n, f = fr.ladder_forces(0.68, 65)
        self.near([n, f, f / n], [981, 294, 0.30], [0.05, 1, 1e-3])
        self.near([0.68 * 784.8, np.tan(np.radians(65))], [534, 2.145], [0.5, 5e-4])
        self.near([fr.slip_position(a) for a in (65, 55)], [0.68, 0.41], 5e-3)
        n, f = fr.ladder_forces(1.0, 75.5)
        self.near(f / n, 0.23, 5e-3)
        self.near(np.degrees(np.arctan(4)), 76, 0.05)

    def test_slope(self):
        phi = np.degrees(np.arctan([0.3, 0.4]))
        self.near(phi, [16.7, 21.8], 0.05)
        push = 200 * np.tan(np.radians([25 - phi[1], 25 + phi[1]]))
        self.near(push, [11, 213], 0.5)

    def test_crate(self):
        self.near(fr.crate_limits(1.5), [400, 333], 0.5)
        self.near(
            [150 * 1.5 / 1000, fr.crate_limits(1.5)[1] * 1.5e-3], [0.225, 0.5], 1e-9
        )

    def test_wedge(self):
        self.near(fr.wedge_forces(10.0), [4.01, 2.09], 5e-3)
        limit = 2 * np.degrees(np.arctan([0.3, 0.05]))
        self.near(limit, [33, 5.7], [0.5, 0.05])
        self.near(fr.wedge_forces(limit[0])[1], 0, 1e-12)

    def test_screw(self):
        for mu in fr.SCREW_MU:
            self.near(fr.screw_efficiency(np.arctan(mu), mu), (1 - mu**2) / 2, 1e-12)

    def test_rope(self):
        turns = [fr.capstan_ratio(0.3, 2 * np.pi * n) for n in (1, 2, 2.5)]
        self.near(turns, [6.6, 43, 111], [0.05, 0.5, 0.5])
        self.near(50 * turns[2] / 1e3, 5.57, 5e-3)
        three = [fr.capstan_ratio(mu, 6 * np.pi) for mu in (0.1, 0.5)]
        self.near(three, [7, 12000], [0.5, 500])
        self.near(1 / np.sin(np.radians(19)), 3, 0.1)

    def test_rolling(self):
        self.near(0.01 * 1500 * 9.81, 150, 5)
        self.near(0.7 * 1500 * 9.81 / 1e3, 10, 0.5)

    def test_exercises(self):
        w, a = 490.5, np.radians(20)
        down, grip = w * np.sin(a), 0.3 * w * np.cos(a)
        self.near([down, grip], [167.8, 138.3], 0.05)
        self.near([down - grip, down + grip], [29.5, 306], 0.1)
        beta = np.log(100) / 0.25
        self.near([beta, beta / (2 * np.pi)], [18.4, 2.93], [0.05, 5e-3])
        self.near(fr.capstan_ratio(0.25, 6 * np.pi), 111, 0.5)
        lead, phi = np.arctan(6 / (30 * np.pi)), np.arctan(0.15)
        self.near(np.degrees([lead, phi]), [3.64, 8.53], 5e-3)
        self.near(300 * np.tan([phi + lead, phi - lead]), [64.7, 25.7], 0.05)
        self.near(fr.screw_efficiency(lead, 0.15), 0.295, 5e-4)
        angle = np.linspace(0, 1, 100001)
        pull = 0.4 * 200 / (np.cos(angle) + 0.4 * np.sin(angle))
        self.near([pull.min(), np.degrees(angle[pull.argmin()])], [74.3, 21.8], 0.05)
        slack = 1200 / fr.capstan_ratio(0.3, np.radians(160))
        torque = (1200 - slack) * 0.1
        self.near([slack, torque], [519, 68.1], [0.5, 0.05])
        self.near(torque * 1500 * 2 * np.pi / 60 / 1e3, 10.7, 0.05)


if __name__ == "__main__":
    unittest.main()
