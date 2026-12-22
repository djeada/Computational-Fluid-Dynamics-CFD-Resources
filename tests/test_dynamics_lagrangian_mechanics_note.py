"""Numbers quoted in the note on Lagrangian mechanics."""

import importlib.util
import unittest
from math import cos, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.linalg import eigh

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


pendulum = load("algorithms/dynamics_double_pendulum_lagrange")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_hoop_equilibrium_and_frequency(self):
        for omega in (4.0, 10.0):
            rest = float(pendulum.hoop_equilibrium(omega))
            h = 1e-4
            v = [pendulum.hoop_potential(rest + k * h, omega) for k in (-1, 0, 1)]
            self.near((v[2] - v[0]) / (2 * h), 0, 1e-8)
            curvature = (v[0] - 2 * v[1] + v[2]) / h**2 * G / pendulum.HOOP_RADIUS
            self.near(np.sqrt(curvature), pendulum.hoop_frequency(omega), 1e-4)
        self.near(pendulum.hoop_equilibrium(0.0), 0, 0)

    def test_equations_follow_from_the_lagrangian(self):
        """d/dt dL/dq' - dL/dq = 0 for the double pendulum, by finite differences."""

        def lagrangian(q, w):
            still = pendulum.energy([*q, 0.0, 0.0])
            return pendulum.energy([*q, *w]) - 2 * still

        q, w = np.array([0.7, -0.4]), np.array([1.1, -2.0])
        acc = np.array(pendulum.accelerations(*q, *w))
        h = 1e-4

        def momentum(t):
            q_t, w_t = q + w * t + 0.5 * acc * t**2, w + acc * t
            steps = h * np.eye(2)
            return np.array(
                [lagrangian(q_t, w_t + s) - lagrangian(q_t, w_t - s) for s in steps]
            ) / (2 * h)

        rate = (momentum(h) - momentum(-h)) / (2 * h)
        slope = [
            (lagrangian(q + s, w) - lagrangian(q - s, w)) / (2 * h)
            for s in h * np.eye(2)
        ]
        self.near(rate, slope, 1e-5)


class NoteTests(Near):
    def test_hoop(self):
        self.near(sqrt(G / 0.2), 7.00, 5e-3)
        self.near(np.degrees(pendulum.hoop_equilibrium(10.0)), 60.6, 0.05)
        self.near(pendulum.hoop_frequency(10.0), 8.71, 5e-3)

    def test_crane(self):
        fixed, free = sqrt(G / 10), sqrt(G / 10 * 5)
        self.near([fixed, free], [0.990, 2.215], 5e-4)
        self.near([2 * pi / fixed, 2 * pi / free], [6.3, 2.8], 0.05)
        mass = np.array([[25.0, 200.0], [200.0, 2000.0]])
        w2, modes = eigh(np.diag([0.0, 200 * G]), mass)
        self.near([w2[0], sqrt(w2[1]), modes[0, 1] / modes[1, 1]], [0, free, -8], 1e-6)

    def test_double_pendulum(self):
        omegas, modes, measured, _ = pendulum.small_amplitude_study()
        self.near(omegas, [2.397, 5.787], 5e-4)
        self.near(omegas / 2 / pi, [0.38, 0.92], 5e-3)
        self.near(measured / omegas, 1, 4e-4)
        t, y = pendulum.integrate(pendulum.LARGE_START, pendulum.LARGE_DURATION)
        self.assertLess(np.abs(pendulum.energy_drift(y)).max(), 5e-9)
        apart = np.abs(pendulum.nudged_release()[1][0] - y[0])
        self.near([t[np.argmax(apart > d)] for d in (1e-3, 1.0)], [8.6, 14.4], 0.1)

    def test_exercises(self):
        self.near([0.045 / 0.15**2, G / 6], [2, 1.635], 1e-9)
        energy = 0.5 * G * 0.4 * (1 - cos(pi / 6))
        rate = sqrt(2 * energy / (0.08 * 0.8))
        self.near([energy, rate], [0.263, 2.87], [5e-4, 5e-3])
        self.near([0.08 * rate, 0.32 * rate], [0.229, 0.917], 5e-4)
        s, x = np.linalg.solve([[cos(pi / 6), 4], [1, cos(pi / 6)]], [0, G / 2])
        self.near([s, x, G / 2], [6.04, -1.31, 4.91], [5e-3, 5e-3, 6e-3])
        mass = np.array([[2.5, 0.2], [0.2, 0.08]])
        w2, modes = eigh(np.diag([200, 1.962]), mass)
        self.near(np.sqrt(w2), [4.77, 10.39], 5e-3)
        self.near(modes[1] / modes[0], [31.5, -3.24], [0.05, 5e-3])
        self.near([np.linalg.det(mass), 200 * 0.08 + 2.5 * 1.962], [0.16, 20.905], 1e-9)
        self.near([200 * 1.962, sqrt(G / 0.4), sqrt(80)], [392.4, 4.95, 8.94], 5e-3)


if __name__ == "__main__":
    unittest.main()
