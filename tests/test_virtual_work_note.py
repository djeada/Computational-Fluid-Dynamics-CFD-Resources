"""Numbers quoted in the note on virtual work and stability."""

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


vw = load("plots/statics_virtual_work_stability")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_clamp(self):
        f = 200 * vw.toggle_advantage(np.radians([20, 5]))
        self.near(f, [275, 1143], 0.5)
        travel = 2 * np.tan(np.radians([20, 5]))
        self.near([3 * travel[0], travel[1]], [2.2, 0.175], [0.05, 5e-4])
        self.near(np.degrees(np.arcsin(2 * 0.15 * 0.01 / 0.2)), 0.86, 5e-3)
        at_5 = np.radians(5)
        ratio = [vw.toggle_advantage(at_5), vw.toggle_advantage(at_5, 0.15)]
        self.near(ratio, [5.7, 4.9], 0.05)
        self.near(vw.toggle_advantage(0.0, 0.15), 33, 0.5)

    def test_pin_friction_circle(self):
        # A link whose end forces touch friction circles on opposite sides.
        length, offset = 0.2, 0.15 * 0.01
        tilt = np.arcsin(2 * offset / length)
        u = np.array([np.cos(tilt), np.sin(tilt)])
        for pin, side in (((0, 0), 1), ((length, 0), -1)):
            middle = np.array([length / 2, 0]) - pin  # the line passes the middle
            self.near(u[1] * middle[0] - u[0] * middle[1], side * offset, 1e-12)

    def test_bar(self):
        self.near(vw.BAR_SPRING / vw.BAR_HEIGHT, 2000, 1e-9)
        tilt = vw.bar_tilt(2500)
        self.near([np.degrees(tilt), tilt], [65, 1.131], [0.5, 5e-4])
        self.near(tilt / np.sin(tilt), 1.25, 1e-9)
        self.near(2000 - 2500 * np.cos(tilt), 936, 0.5)
        self.assertEqual(vw.bar_tilt(1999), 0)
        load = vw.bar_load(np.radians([10, 20]), np.radians(2)) / 1e3
        self.near(load, [1.61, 1.84], 5e-3)

    def test_arch(self):
        self.near(vw.equilibrium_load(np.radians(20)), 214, 0.6)
        theta, load = vw.limit_point()
        self.near([np.degrees(theta), load], [17.6, 221], [0.05, 0.5])
        self.near(8000 * np.sin(theta) ** 3, load, 1e-6)
        after = [np.degrees(r) for r, stable in vw.equilibria(load * 1.001) if stable]
        self.near(after, [-34], 0.5)
        self.assertEqual(len(vw.equilibria(180.0)), 3)
        self.assertEqual(len(vw.equilibria(240.0)), 1)

    def test_exercises(self):
        self.near(500 * vw.toggle_advantage(np.radians(10)), 1418, 0.5)
        angle = np.arctan(0.05)
        self.near(np.degrees(angle), 2.86, 5e-3)
        self.near(500 * vw.toggle_advantage(angle, 0.15) / 1e3, 3.84, 6e-3)
        self.near(196.2 / (2 * np.tan(np.pi / 3)), 56.6, 0.05)
        self.near(3 / np.tan(np.radians([30, 10])), [5.2, 17.0], 0.05)
        roots = sorted(vw.equilibria(150.0))
        self.near(np.degrees([r for r, _ in roots]), [-33.1, 8.7, 25.0], 0.05)
        self.assertEqual([bool(s) for _, s in roots], [True, False, True])


if __name__ == "__main__":
    unittest.main()
