"""Numbers quoted in the note on rigid body kinetics."""

import importlib.util
import unittest
from math import cos, exp, pi, radians, sin, sqrt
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


bodies = load("plots/dynamics_rolling_and_falling")
euler = load("algorithms/dynamics_torque_free_rigid_body")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_rates_for_any_order_of_the_moments(self):
        sorted_rates = euler.linear_rates(np.array([1.0, 2.0, 3.0]))
        mixed = euler.linear_rates(np.array([2.0, 1.0, 3.0]))
        self.near(mixed, np.array(sorted_rates)[[1, 0, 2]], 1e-12)

    def test_separatrix_has_the_energy_of_the_middle_axis(self):
        inertia = euler.principal_inertia()
        for side in (-1, 1):
            h = euler.separatrix(inertia, side)
            self.near(np.sum(h**2, axis=0), 1, 1e-12)
            self.near(np.sum(h**2 / inertia[:, None], axis=0) * inertia[1], 1, 1e-12)

    def test_momentum_path_stays_on_its_energy_line(self):
        inertia = euler.principal_inertia()
        path = euler.momentum_path([1.0, 0.5, 0.2], inertia, duration=5.0)
        energy = np.sum(path**2 / inertia[:, None], axis=0)
        self.near(energy / energy[0], 1, 1e-7)

    def test_rod_conserves_energy_and_obeys_newton(self):
        omega, _, along, across = bodies.falling_rod(35.0)
        m, length = bodies.ROD_MASS, bodies.ROD_LENGTH
        phi = radians(35)
        self.near(m * length**2 / 6 * omega**2, m * G * length / 2 * sin(phi), 1e-9)
        # Vertical acceleration of the centre by finite differences of its height.
        h = 1e-4
        t = np.array([-h, 0, h])
        alpha = bodies.falling_rod(35.0)[1]
        angle = phi + omega * t + 0.5 * alpha * t**2
        y = -0.5 * length * np.sin(angle)
        force = along * sin(phi) + across * cos(phi)
        self.near((y[0] - 2 * y[1] + y[2]) / h**2, force / m - G, 1e-3)

    def test_bowling_ball_meets_rolling_condition(self):
        v, rim = bodies.bowling_ball(np.array([bodies.rolling_start(), 10.0]))
        self.near(v, rim, 1e-12)


class NoteTests(Near):
    def test_race(self):
        a, need = zip(*(bodies.slope_motion(25.0, k) for k in (0.4, 0.5, 1.0)))
        self.near(a, [2.96, 2.76, 2.07], 5e-3)
        self.near(
            [need[1] / cos(radians(25)), 8 * G * need[1]], [0.155, 11.1], [5e-4, 0.05]
        )
        self.near([bodies.slip_angle(k) for k in (1, 0.5, 0.4)], [31, 42, 46], 0.5)
        steep = [bodies.slope_motion(55.0, k)[0] for k in (0.4, 0.5, 1.0)]
        self.near(steep, G * (sin(radians(55)) - 0.3 * cos(radians(55))), 1e-12)

    def test_bowling(self):
        t = bodies.rolling_start()
        path = 8 * t - 0.04 * G * t**2
        self.near(
            [t, path, bodies.bowling_ball(t)[0]], [2.91, 20.0, 5.71], [5e-3, 0.05, 5e-3]
        )

    def test_rod_and_pulley(self):
        _, alpha, along, across = bodies.falling_rod(0.0)
        self.near(
            [alpha, across, along, alpha * 1.2 / G],
            [12.3, 7.4, 0, 1.5],
            [0.05, 0.05, 1e-9, 1e-9],
        )
        omega, _, along, _ = bodies.falling_rod(90.0)
        self.near([omega, along], [4.95, 73.6], [5e-3, 0.05])
        a = 2 * G / 12
        self.near(
            [a, 6 * (G - a), 4 * (G + a), 0.2 * G], [1.635, 49.05, 45.78, 1.962], 5e-3
        )

    def test_box(self):
        inertia = euler.principal_inertia()
        self.near(1e3 * inertia, [0.454, 1.704, 2.083], 5e-4)
        rate = euler.linear_rates(inertia)[1]
        self.near(rate, 7.08, 5e-3)
        self.assertTrue(900 < exp(rate) < 1300)
        for eps, quoted in ((1e-2, 1.1), (1e-4, 1.7)):
            t, omega = euler.spin(1, eps=eps)
            flips = t[np.nonzero(np.diff(np.sign(omega[1])))[0]]
            self.near(flips[0], quoted, 0.05)
            if eps == 1e-2:
                self.near(np.diff(flips), 1.8, 0.05)

    def test_inertia_and_exercises(self):
        inertia = 2 / 3 + 0.005 + 1
        self.near(inertia, 1.672, 5e-4)
        omega = sqrt(3 * G * (2 / 3) / inertia)
        self.near([omega, 2 * pi / omega], [3.43, 1.83], 5e-3)
        self.near(2 * 2.25 / 12 + 2 * 0.0625, 0.5, 1e-12)
        self.near([G / 2, 5 * G / 2], [4.91, 24.5], [6e-3, 0.05])


if __name__ == "__main__":
    unittest.main()
