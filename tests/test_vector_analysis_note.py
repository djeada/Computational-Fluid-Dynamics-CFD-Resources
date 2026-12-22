"""Numbers quoted in the note on vector analysis."""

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


rot = load("plots/fundamentals_coordinate_rotation")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_barge(self):
        pull = rot.ROPE_PULL * np.array(
            [np.cos(np.radians(20)), np.sin(np.radians(20))]
        )
        self.near(pull, [470, 171], 0.5)
        self.near(1 - np.cos(np.radians(20)), 0.06, 5e-3)

    def test_cable(self):
        t = rot.force_along(rot.CABLE_A, rot.CABLE_B, 500)
        self.near(t, [256, 384, -192], 0.5)
        self.near(t / 500, [0.512, 0.768, -0.384], 5e-4)
        self.near([61**0.5, 500 / 61**0.5], [7.81, 64], [5e-3, 0.05])
        self.near(rot.direction_angles(t), [59.2, 39.8, 112.6], 0.05)

    def test_products(self):
        f, d = np.array([30, -40, 20.0]), np.array([5, 2, -3.0])
        self.near(f @ d, 10, 1e-12)
        size = [np.linalg.norm(f), np.linalg.norm(d)]
        self.near(size, [53.9, 6.16], [0.05, 5e-3])
        self.near(np.prod(size), 332, 0.5)
        self.near(np.degrees(np.arccos(10 / np.prod(size))), 88.3, 0.05)
        m = np.cross([2, 1, -1], [4, -3, 5])
        self.near(m, [2, -14, -10], 1e-12)
        self.near([m @ [4, -3, 5], m @ [2, 1, -1]], 0, 1e-12)
        a, b, c = np.random.default_rng(0).normal(size=(3, 3))
        self.near(np.cross(a, np.cross(b, c)), b * (a @ c) - c * (a @ b), 1e-12)
        self.near(a @ np.cross(b, c), b @ np.cross(c, a), 1e-12)

    def test_rotation(self):
        self.near(rot.transform([300, 400], 30), [459.8, 196.4], 0.05)
        self.near(np.degrees(np.arctan2(400, 300)), 53.1, 0.05)
        x, z = rot.rotation_matrix_x, rot.rotation_matrix_z
        self.near(z(30) @ z(30).T, np.eye(3), 1e-12)
        self.assertGreater(np.abs(x(90) @ z(90) - z(90) @ x(90)).max(), 0.9)
        gap = x(1) @ z(1) @ (z(1) @ x(1)).T
        self.near(np.degrees(np.arccos((np.trace(gap) - 1) / 2)), 0.02, 5e-3)

    def test_exercises(self):
        a = np.array([3, -4, 12.0])
        self.near(rot.direction_angles(a), [76.7, 107.9, 22.6], 0.05)
        f, u = np.array([30, -40, 20.0]), np.array([2, -2, 1]) / 3
        across = f - (f @ u) * u
        self.near(f @ u, 53.3, 0.05)
        self.near(across, [-5.56, -4.44, 2.22], 5e-3)
        self.near(np.linalg.norm(across), 7.45, 5e-3)
        n = np.cross([-1, 2, 0], [-1, 0, 3])
        self.near(n, [6, 3, 2], 0)
        self.near(np.linalg.norm(n), 7, 1e-12)
        self.near(37**0.5, 6.08, 5e-3)
        t = rot.rotation_matrix_z(30) @ [256, 384, -192]
        self.near(t, [413.8, 204.6, -192], 0.1)
        self.near(np.linalg.norm(t), 500, 0.5)


if __name__ == "__main__":
    unittest.main()
