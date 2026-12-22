"""Numbers quoted in the note on particle kinematics."""

import importlib.util
import unittest
from math import asin, atan2, cos, degrees, exp, hypot, radians, sin, sqrt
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


paths = load("plots/dynamics_path_coordinates")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_straight_path_has_infinite_radius(self):
        v, a = np.array([[3.0], [0.0]]), np.array([[2.0], [0.0]])
        _, a_t, a_n, _, e_n, rho = paths.normal_tangential(v, a)
        self.near([a_t[0], a_n[0]], [2, 0], 1e-12)
        self.near(e_n[:, 0], [0, 1], 1e-12)
        self.assertTrue(np.isinf(rho[0]))
        with self.assertRaises(ValueError):
            paths.normal_tangential(np.zeros((2, 1)), a)

    def test_braking_speed_agrees_with_time_integration(self):
        v0 = 20.0
        t = np.linspace(0, v0 / paths.BRAKING, 50)
        x = v0 * paths.REACTION_TIME + v0 * t - 0.5 * paths.BRAKING * t**2
        self.near(paths.braking_speed(x, v0), v0 - paths.BRAKING * t, 1e-6)
        self.near(paths.braking_speed(100.0, v0), 0, 0)


class NoteTests(Near):
    def test_two_cars(self):
        slow, fast = paths.CAR_SPEEDS
        self.near([slow, fast], [13.89, 16.67], 5e-3)
        self.near([slow**2 / 16, fast**2 / 16], [12.06, 17.36], 5e-3)
        stop = paths.stopping_distance(slow)
        self.near([stop, paths.stopping_distance(fast)], [25.95, 34.03], 5e-3)
        self.near(stop - fast, 9.28, 5e-3)
        hit = float(paths.braking_speed(stop, fast))
        self.near([hit, 3.6 * hit], [11.4, 41], [0.05, 0.5])
        wet = paths.stopping_distance(slow, decel=4.0)
        hit = float(paths.braking_speed(wet, fast, decel=4.0))
        self.near(
            [wet, wet - fast, hit, 3.6 * hit],
            [38.0, 21.3, 10.3, 37],
            [0.05] * 3 + [0.5],
        )

    def test_boat_and_river(self):
        self.near(4 * exp(-1), 1.47, 5e-3)
        self.near([degrees(asin(0.6)), 5 * cos(asin(0.6))], [36.9, 4], [0.05, 1e-9])

    def test_projectile_and_bend(self):
        self.near(1600 / G, 163, 0.5)
        flight = 2 * paths.LAUNCH_SPEED * np.sin(paths.LAUNCH_ANGLE) / G
        _, v, a = paths.projectile_state(0.12 * flight)
        speed, _, a_n, _, _, rho = paths.normal_tangential(v, a)
        self.near([speed[0], a_n[0], rho[0]], [26.0, 7.27, 93], [0.05, 5e-3, 0.5])
        v, radius = paths.ROAD_SPEED, paths.ROAD_RADIUS
        self.near([v, v**2 / radius], [22.2, 1.65], [0.05, 5e-3])
        self.near([70 / v, v**3 / radius / 70], [3.15, 0.52], 5e-3)

    def test_polar(self):
        a = paths.polar_acceleration(0.6, 0.5, 0.0, 2.0, 0.0)
        self.near([*a, hypot(*a)], [-2.4, 2.0, 3.12], [1e-9, 1e-9, 5e-3])

    def test_exercises(self):
        t = sqrt(90 / G)
        self.near([t, 15 * t, G * t], [3.03, 45.4, 29.7], [5e-3, 0.05, 0.05])
        self.near([hypot(15, G * t), degrees(atan2(G * t, 15))], [33.3, 63.2], 0.05)
        self.near(2500 * sin(radians(60)) / G, 220.7, 0.05)
        heights = [(50 * sin(radians(d))) ** 2 / 2 / G for d in (30, 60)]
        self.near(heights, [31.9, 95.6], 0.05)
        self.near(hypot(4, 2), 4.47, 5e-3)
        # Overflight: finite differences of the distance to the aircraft.
        h = 0.01
        r = [hypot(1000, 200 * k * h) for k in (-1, 0, 1)]
        self.near((r[0] - 2 * r[1] + r[2]) / h**2, 40, 0.01)


if __name__ == "__main__":
    unittest.main()
