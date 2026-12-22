"""Numbers quoted in the note on particle kinetics."""

import importlib.util
import unittest
from math import atanh, cos, degrees, pi, radians, sin, sinh, sqrt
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


ball = load("algorithms/dynamics_projectile_drag")
orbits = load("plots/dynamics_curves_and_orbits")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_optimum_angle_is_not_a_search_bound(self):
        # Strong drag moves the best angle below 20 degrees, the old lower bound.
        angle, best = ball.optimum_angle(50.0)
        for other in (angle - 2, angle + 2):
            self.assertLess(ball.flight_range(other, 50.0), best)
        self.assertLess(angle, 19.0)

    def test_no_drag_limits(self):
        self.assertTrue(np.isinf(ball.terminal_speed(0.0)))
        self.near(ball.fall_speed(2.0, 0.0), 2 * G, 1e-12)

    def test_banked_bend_forces(self):
        low, high = orbits.bend_speeds(20.0, 0.3)
        for speed, sign in ((high, 1), (low, -1)):
            normal, friction = orbits.bend_forces(speed)
            self.near(friction / normal, sign * 0.3, 1e-9)
        self.assertTrue(np.isinf(orbits.bend_speeds(80.0, 0.3)[1]))

    def test_orbit_integration_matches_the_conic(self):
        r = orbits.EARTH_RADIUS + orbits.LAUNCH_ALTITUDE
        e, axis = orbits.orbit_elements(r, 9000.0)
        t, s = orbits.fly_orbit(9000.0, orbits.orbit_period(axis))
        self.near(s[:, -1], [0, r, 9000, 0], [5, 5, 0.01, 0.01])
        radius = np.hypot(s[0], s[1])
        cos_theta = s[1] / radius  # angle from the launch point, the perigee
        self.near(axis * (1 - e**2) / (1 + e * cos_theta) / radius, 1, 1e-6)
        h = s[0] * s[3] - s[1] * s[2]
        self.near(h / h[0], 1, 2e-7)


class NoteTests(Near):
    def test_block_and_coriolis(self):
        normal = 98.1 * cos(radians(30))
        self.near([normal, 0.2 * normal], [84.96, 16.99], 5e-3)
        self.near(
            [49.05 - 0.2 * normal, (49.05 - 0.2 * normal) / 10], [32.06, 3.21], 5e-3
        )
        self.near(2 * 7.29e-5 * 30 * sin(radians(45)), 0.003, 5e-4)

    def test_bend(self):
        low, high = orbits.bend_speeds(20.0, 0.3)
        ideal, flat = orbits.bend_speeds(20.0, 0)[1], orbits.bend_speeds(0.0, 0.3)[1]
        self.near([flat, ideal, high, low], [21.0, 23.1, 33.1, 9.2], 0.05)
        self.near(3.6 * np.array([flat, ideal, high, low]), [76, 83, 119, 33], 0.5)
        normal, friction = orbits.bend_forces(high)
        total = 1500 * high**2 / 150
        self.near(
            np.array([1500 * G, normal, friction, total]) / 1e3,
            [14.7, 17.6, 5.3, 11.0],
            0.05,
        )
        self.near([degrees(np.arctan(0.3)), total / 1500], [16.7, 7.3], 0.05)

    def test_orbits(self):
        r = 6771e3
        v = orbits.circular_speed(r)
        self.near([v, sqrt(2) * v], [7673, 10851], 0.5)
        self.near(
            [orbits.orbit_period(r), orbits.orbit_period(r) / 60],
            [5545, 92.4],
            [0.5, 0.05],
        )
        pull = orbits.GM_EARTH / r**2
        self.near([pull, (6371 / 6771) ** 2], [8.7, 0.89], [0.05, 5e-3])
        self.near(orbits.fly_orbit(6000.0, 4000.0)[0][-1] / 60, 8, 0.15)
        e, axis = orbits.orbit_elements(r, 9000.0)
        far = axis * (1 + e)
        self.near([e, axis / 1e3, far / 1e3], [0.376, 10850, 14929], [5e-4, 0.5, 0.5])
        self.near([9000 * r / far, orbits.orbit_period(axis)], [4082, 11247], 0.5)
        r = (orbits.GM_EARTH * 86164**2 / 4 / pi**2) ** (1 / 3)
        self.near(
            [r / 1e3, r / 1e3 - 6371, 2 * pi * r / 86164e3],
            [42160, 35790, 3.07],
            [5, 5, 0.005],
        )

    def test_ball(self):
        k = ball.drag_constant()
        self.near(
            [k, ball.MASS * k * 1600, ball.MASS * G],
            [0.00606, 1.41, 1.42],
            [5e-6, 5e-3, 5e-3],
        )
        self.near([ball.terminal_speed(), 1600 / G], [40.2, 163], [0.05, 0.5])
        self.near(
            [ball.flight_range(45.0), *ball.optimum_angle()], [96.5, 41.0, 97.2], 0.05
        )
        t = atanh(0.9) * ball.terminal_speed() / G
        self.near(
            [atanh(0.9), t, G * t, 0.9 * ball.terminal_speed()],
            [1.472, 6.04, 59.2, 36.2],
            [5e-4, 5e-3, 0.05, 0.05],
        )
        self.near(ball.fall_speed(t), 0.9 * ball.terminal_speed(), 1e-9)

    def test_rest(self):
        self.near([1e4 / G, 1e4 / G / 2, 1e4 / G / 4], [1019, 510, 255], 0.5)
        self.near(1.5 * 1e4 / G, 1529, 0.5)
        self.near([sqrt(50 * G), 3.6 * sqrt(50 * G)], [22, 80], 0.5)
        self.near([70 * 11.31, 70 * 11.31 / G], [792, 80.7], [0.5, 0.05])
        n = 196.2 * cos(radians(25))
        w = 196.2 * sin(radians(25))
        self.near(
            [n, 0.3 * n, w, (200 - w - 0.3 * n) / 20],
            [177.8, 53.3, 82.9, 3.19],
            [0.05] * 3 + [5e-3],
        )
        rate = 0.3 * sinh(1.5)
        self.near([rate, 0.2 * 2 * rate * 3], [0.639, 0.767], 5e-4)


if __name__ == "__main__":
    unittest.main()
