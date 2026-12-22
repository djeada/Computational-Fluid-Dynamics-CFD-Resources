"""Numbers quoted in the note on rigid body kinematics."""

import importlib.util
import unittest
from math import atan, degrees, hypot, radians, sin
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


crank = load("algorithms/dynamics_slider_crank_kinematics")
bodies = load("plots/dynamics_rolling_and_falling")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_short_rod_is_refused(self):
        with self.assertRaises(ValueError):
            crank.kinematics(1.5, r=0.4, l=0.3)
        crank.kinematics(0.3, r=0.4, l=0.3)  # still within reach

    def test_wheel_matches_translation_plus_rotation(self):
        r, v = bodies.WHEEL_RADIUS, bodies.WHEEL_SPEED
        angle = np.linspace(0, 2 * np.pi, 13)
        x, y = r * np.sin(angle), r + r * np.cos(angle)
        u, w = bodies.wheel_velocity(x, y)
        self.near(u, v + v * np.cos(angle), 1e-12)
        self.near(w, -v * np.sin(angle), 1e-12)


class NoteTests(Near):
    def test_wheel(self):
        speed = np.hypot(*bodies.wheel_velocity([0, 0.3], [0.6, 0.3]))
        self.near(speed, [6, 4.24], 5e-3)
        self.near(100 * 0.3, 30, 1e-9)

    def test_crank_at_60(self):
        k = crank.kinematics(radians(60))
        self.near(k["r_BA"], [0.2872, -0.0866], 5e-5)
        self.near(k["v_A"], [-0.866, 0.5], 5e-4)
        self.near(
            [k["w_AB"], k["v_B"], k["w_AB"] ** 2], [-1.741, -1.017, 3.030], [5e-4] * 3
        )
        self.near([k["alpha_AB"], k["a_B"]], [29.2, -3.34], [0.05, 5e-3])
        self.near(crank.instantaneous_centre(radians(60))[1], 0.584, 5e-4)

    def test_whole_turn(self):
        theta = np.linspace(0, np.pi, 20001)
        v = crank.kinematics(theta)["v_B"]
        self.near([-v.min(), np.degrees(theta[v.argmin()])], [1.055, 73], [5e-4, 0.5])
        self.near(crank.kinematics(np.array([0, np.pi]))["a_B"], [-13.3, 6.7], 0.05)
        exact = crank.kinematics(theta)["a_B"]
        self.near(crank.approximate_piston_acceleration(theta), exact, 0.25)
        engine = crank.kinematics(0.0, w=100 * np.pi, r=0.045, l=0.144)["a_B"]
        self.near([-engine, -engine / 9.81], [5800, 600], [50, 10])

    def test_earth(self):
        train = 2 * 7.29e-5 * 30 * sin(radians(45))
        self.near([train, 100 * train], [0.0031, 0.31], [5e-5, 5e-3])
        plane = 2 * 7.29e-5 * 250 * sin(radians(45))
        self.near([plane, degrees(atan(plane / 9.81))], [0.0258, 0.15], [5e-5, 5e-3])

    def test_exercises(self):
        w = 60 * np.pi
        self.near(
            [w, w / 30, 15 * w, 15 * w / 2 / np.pi],
            [188.5, 6.28, 2827, 450],
            [0.05, 5e-3, 0.5, 1e-9],
        )
        # Ladder: differentiate 25 = x^2 + y^2.
        self.near(3 * 0.6 / 4, 0.45, 1e-12)
        self.near(crank.kinematics(0.0)["w_AB"], -3.33, 5e-3)
        self.near(hypot(2.4, 10), 10.3, 0.05)


if __name__ == "__main__":
    unittest.main()
