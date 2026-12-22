"""Numbers quoted in the note on force systems, and the fixes in its script."""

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


res = load("plots/fundamentals_force_resultant")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_slab(self):
        self.near(res.slab_resultant(), [100, 1.6, 1.5], 1e-12)
        ends = res.base_pressure(np.array([-2.0, 2.0]), 100, -0.4)
        self.near(ends, [13.3, 3.3], 0.05)
        self.near([100 / 12, 40 / (3 * 16 / 6)], [8.33, 5], 5e-3)
        self.near(ends[0] / (100 / 12), 1.6, 1e-9)
        # The pressures integrate to the load and to its moment about the centre.
        x = np.linspace(-2, 2, 2001)
        q = 3 * res.base_pressure(x, 100, -0.4)
        self.near([np.trapezoid(q, x), np.trapezoid(q * x, x)], [100, -40], 1e-3)
        with self.assertRaises(ValueError):
            res.base_pressure(x, 100, 0.7)

    def test_plate(self):
        vectors, points = res.force_vectors()
        self.near(vectors[1], [150, -259.8], 0.05)
        moments = [res.moment_2d(p, f) for p, f in zip(points, vectors, strict=True)]
        self.near(moments, [-200, -949.5, 125], 0.1)
        total, moment = res.resultant(vectors, points)
        self.near(total, [-100, -659.8], 0.05)
        self.near([moment, np.hypot(*total)], [-624.5, 667.3], 0.06)
        self.near(-moment / np.hypot(*total), 0.936, 5e-4)
        self.near(res.axis_intercept(total, moment), 0.947, 5e-4)
        self.near(res.axis_intercept(total, moment, y=2.0), 1.250, 5e-4)

    def test_horizontal_resultant_is_refused(self):
        with self.assertRaises(ValueError):
            res.axis_intercept(np.array([100.0, 0.0]), 50.0)

    def test_wrench(self):
        f = np.array([[0, 0, -400], [300, 0, 0], [0, 200, 0.0]])
        p = np.array([[1, 0, 0], [0, 2, 0], [0, 0, 1.5]])
        r, m = f.sum(axis=0), np.cross(p, f).sum(axis=0)
        self.near(m, [-300, 400, -600], 1e-9)
        self.near([r @ m, r @ r], [230000, 290000], 1e-6)
        pitch = r @ m / (r @ r)
        self.near([pitch, np.linalg.norm(r)], [0.793, 538.5], [5e-4, 0.05])
        self.near(pitch * np.linalg.norm(r), 427, 0.5)
        q = np.cross(r, m) / (r @ r)
        self.near(q, [0.138, 1.034, 0.621], 5e-4)
        self.near(np.cross(q, r) + pitch * r, m, 1e-9)

    def test_gate(self):
        f, z = res.gate_faces(3)
        self.near(f, [9.81, 29.43, 49.05], 1e-9)
        self.near([f.sum(), f @ z], [88.29, 93.2], [1e-9, 0.05])
        self.near(9.81 * 3, 29.4, 0.05)
        for n, percent in ((1, 50), (3, 5.6), (6, 1.4)):
            f, z = res.gate_faces(n)
            error = 100 * (f @ z / 88.29 - 1)
            self.near(error, percent, 0.05)
            self.near(error, 50 / n**2, 1e-9)

    def test_exercises(self):
        t1 = 500 * np.array([4, 6, -3]) / 61**0.5
        t2 = 400 * np.array([-2, 3, -6]) / 7
        self.near(t1, [256.1, 384.1, -192.1], 0.05)
        self.near(t2, [-114.3, 171.4, -342.9], 0.05)
        self.near(t1 + t2, [141.8, 555.5, -534.9], 0.06)
        self.near(np.linalg.norm(t1 + t2), 784, 0.5)
        five = (*res.SLAB_LOADS, (20, 4, 1.5))
        self.near(res.slab_resultant(five), [120, 2, 1.5], 1e-12)
        self.near([6 + 9, (9 + 20.25) / 15], [15, 1.95], 1e-12)
        r, m = np.array([0, 0, 500.0]), np.array([300, -200, 400.0])
        self.near(r @ m / (r @ r), 0.8, 1e-12)
        q = np.cross(r, m) / (r @ r)
        self.near(q, [0.4, 0.6, 0], 1e-12)
        self.near(np.cross(q, r), [300, -200, 0], 1e-9)
        self.near(88.29 * np.array([2, 1.5]) / 3, [58.9, 44.1], 0.05)


if __name__ == "__main__":
    unittest.main()
