"""Numbers quoted in the note on impulse and momentum."""

import importlib.util
import unittest
from math import atan2, cos, degrees, exp, hypot, log, pi, radians, sin, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]
G = 9.81


def load(path):
    spec = importlib.util.spec_from_file_location(
        path.replace("/", "_"), ROOT / "scripts" / path / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


impact = load("plots/dynamics_impacts")
rocket = load("algorithms/dynamics_variable_mass_rocket")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_pulse_has_the_impulse_and_the_stopping_length(self):
        t = np.linspace(0, 0.03, 20001)
        force = impact.half_sine_pulse(t, 1042.0, 0.03)
        self.near(np.trapezoid(force, t), 1042, 1e-3)
        speed = 10.0 * (1 - np.cumsum(force) * t[1] / 1042.0)
        self.near(np.trapezoid(speed, t), impact.stopping_length(10.0, 0.03), 1e-4)

    def test_collision_conserves_momentum(self):
        for e in (0.0, 0.4, 1.0):
            a, b = impact.collide(2.0, 5.0, 3.0, -1.0, e)
            self.near([2 * a + 5 * b, b - a], [1, 4 * e], 1e-12)
            lost = 0.5 * (2 * 9 + 5) - 0.5 * (2 * a**2 + 5 * b**2)
            self.near(impact.energy_loss(2.0, 5.0, 3.0, -1.0, e), lost, 1e-12)

    def test_burn_rate_changes_the_burn(self):
        t, s = rocket.burn(drag=False, flow=20.0)
        self.near(t[-1], 35, 1e-12)
        self.near(s[1, -1], rocket.ideal_speed(70.0) - 35 * G, 1e-5)
        with self.assertRaises(ValueError):
            rocket.burn(flow=3.0)


class NoteTests(Near):
    def test_crash(self):
        impulse = 75 * 50 / 3.6
        peak = [impact.half_sine_pulse(d / 2, impulse, d) for d in (0.1, 0.03)]
        self.near([impulse, impulse / 100], [1042, 10.4], [0.5, 0.05])
        self.near(peak, [16.4e3, 54.5e3], 50)
        self.near(peak[0] / 75 / G, 22, 0.5)
        self.near(
            [impact.stopping_length(50 / 3.6, d) for d in (0.1, 0.03)],
            [0.69, 0.21],
            5e-3,
        )
        self.near([75 * G, 7.5 * G], [736, 74], 0.5)

    def test_collisions(self):
        self.near(impact.collide(2, 3, 6, 0, 0.7), [-0.12, 4.08], 1e-9)
        self.near(impact.energy_loss(2, 3, 6, 0, 0.7), 11.0, 0.05)
        along, away = 10 * cos(radians(40)), 8 * sin(radians(40))
        self.near([along, away, hypot(along, away)], [7.66, 5.14, 9.23], 5e-3)
        self.near(degrees(atan2(away, along)), 33.9, 0.05)

    def test_ballistic_pendulum(self):
        swing = sqrt(0.3 * G)
        self.near([swing, 201 * swing], [1.716, 345], [5e-4, 0.5])
        self.near(
            [0.005 * (201 * swing) ** 2, 1.005 * swing**2], [595, 3.0], [0.5, 0.05]
        )
        self.near(sqrt(2 * 2.01 * G * 0.15 / 0.01), 24, 0.5)

    def test_skater_and_jet(self):
        w = 4 * pi
        ratio = 3.5 / 1.2
        self.near(
            [2 * ratio, 1.75 * w**2, 0.6 * (ratio * w) ** 2],
            [5.83, 276, 806],
            [5e-3, 0.5, 0.5],
        )
        force = 800 * (cos(radians(120)) - 1), 800 * sin(radians(120))
        self.near([*force, hypot(*force)], [-1200, 693, 1386], 0.5)

    def test_rocket(self):
        self.near([rocket.ideal_speed(70.0), exp(9000 / 2500)], [3010, 37], 0.5)
        _, s = rocket.burn()
        self.near(s[1:, -1], [1983, 687, 341], 0.5)
        self.near([s[0, -1] / 1e3, 25e3 / 1e3 / G], [50, 2.55], [0.5, 5e-3])
        _, g_loss, d_loss = rocket.loss_study([1.2, 4.0, 6.0])
        self.near(g_loss[0], 1458, 0.5)
        total = g_loss + d_loss
        self.assertLess(abs(total[1] / total[2] - 1), 0.02)

    def test_exercises(self):
        self.near([0.15 * 70, 15 * 70], [10.5, 1050], 1e-9)
        self.near([sqrt(0.64), 0.64**5], [0.8, 0.107], 5e-4)
        self.near(
            [6 * sqrt(2), 0.6 * 225 + 0.9 * 100, 1.5 * 72], [8.49, 225, 108], 5e-3
        )
        a, b = impact.collide(1, 1, 4 * cos(radians(30)), 0, 0.9)
        self.near([a, b, hypot(a, 2)], [0.173, 3.291, 2.01], [5e-4, 5e-4, 5e-3])
        self.near(degrees(atan2(2, a)), 85.1, 0.05)
        first, second = 2500 * log(1000 / 450), 2500 * log(360 / 130)
        single = 2500 * log(1000 / 220)
        self.near(
            [first, second, first + second, single], [1996, 2546, 4543, 3785], 0.5
        )
        self.near(first + second - single, 757, 0.5)


if __name__ == "__main__":
    unittest.main()
