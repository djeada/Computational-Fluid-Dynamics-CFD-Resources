"""Numbers quoted in the note on moments and couples."""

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


mom = load("algorithms/fundamentals_moment_about_axis")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_spanner(self):
        self.near(mom.spanner_moment(np.array([90, 60, 30])), [60, 52, 30], 0.05)
        self.near(
            [200 * np.sin(np.pi / 3), 0.3 * np.sin(np.pi / 3)], [173, 0.26], [0.5, 5e-3]
        )
        # Using the length instead of the arm at 60 degrees.
        self.near(60 / mom.spanner_moment(60) - 1, 0.15, 5e-3)

    def test_beam(self):
        rb = (10 * 2 + 15 * 4) / 6
        self.near([rb, 25 - rb], [13.33, 11.67], 5e-3)

    def test_bracket(self):
        m = mom.moment_about_point([0, 0, 0], mom.POINT, mom.FORCE)
        self.near(m, [60, 5, -100], 1e-9)
        self.near([np.linalg.norm(m), m @ mom.FORCE], [116.7, 0], [0.05, 1e-9])
        axis, across = mom.split_moment(m, mom.AXIS_DIRECTION)[:2]
        self.near(
            mom.moment_about_axis([0, 0, 0], [2, 1, 2], mom.POINT, mom.FORCE), -25, 1e-9
        )
        self.near(np.sqrt(np.linalg.norm(m) ** 2 - 25**2), 114, 0.05)
        point, axis_q, _ = mom.invariance_study()
        self.near([point.min(), point.max()], [25.3, 342], [0.05, 0.5])
        self.near(axis_q, -25, 1e-9)
        self.assertGreater(116.7 / 25, 4.5)

    def test_couples(self):
        self.near(2 * mom.HAND_FORCE * mom.WHEEL_RADIUS, 19, 1e-12)
        self.near(190 * 0.10, 19, 1e-12)
        self.near(10 * 0.25, 2.5, 1e-12)

    def test_exercises(self):
        f = 500 * np.array([np.cos(np.pi / 6), 0.5])
        m = 2 * f[1] - f[0]
        self.near([f[0], m, m / 500], [433, 67.0, 0.134], [0.05, 0.05, 5e-4])
        force, p = [-40, 60, -80], np.array([1.5, 2, 0.5])
        self.near(np.cross(p, force), [-190, 100, 170], 1e-9)
        self.near(np.cross(p - [3, 0, 4], force), [50, 20, -10], 1e-9)
        for a in ([0, 0, 0], [3, 0, 4]):
            self.near(mom.moment_about_axis(a, [3, 0, 4], p, force), 22, 1e-9)
        self.near(-10 + 18 - 40 + 12, -20, 0)
        self.near(20 / 12, 1.67, 5e-3)
        c = np.cross([1, -2, 0], [0, 0, 30])
        self.near(c, [-60, -30, 0], 0)
        self.near(
            [np.linalg.norm(c), 30 * 5**0.5, 5**0.5],
            [67.1, 67.1, 2.24],
            [0.05, 0.05, 5e-3],
        )
        self.near(110 / 0.4, 275, 1e-9)
        self.near(110 * np.sin(np.radians(70)), 103, 0.5)
        self.near(1 - np.sin(np.radians([70, 45])), [0.06, 0.29], 5e-3)


if __name__ == "__main__":
    unittest.main()
