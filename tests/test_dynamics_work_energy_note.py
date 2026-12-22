"""Numbers quoted in the note on work and energy."""

import importlib.util
import unittest
from math import pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.integrate import solve_ivp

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
pendulum = load("algorithms/dynamics_double_pendulum_lagrange")
bodies = load("plots/dynamics_rolling_and_falling")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_loop_against_integration(self):
        """Bead on the inside of the circle, from h = 2.2 R at the entry."""
        r, ratio = bodies.LOOP_RADIUS, 2.2

        def rhs(_t, s):
            return [s[1], -G / r * np.sin(s[0])]

        def push(_t, s):
            return r * s[1] ** 2 / G + np.cos(s[0])

        push.terminal = True
        start = [0.0, np.sqrt(2 * G * ratio * r) / r]
        sol = solve_ivp(rhs, (0, 3), start, events=push, rtol=1e-10, atol=1e-12)
        self.near(sol.y[0, -1], bodies.loop_end(ratio)[1], 1e-6)
        self.near(push(0, start), bodies.loop_force(0.0, ratio), 1e-9)

    def test_flight_ends_on_the_circle(self):
        for ratio in (1.5, 1.8, 2.2, 2.45):
            x, y = bodies.flight_after_leaving(ratio)
            radius = np.hypot(x, y) / bodies.LOOP_RADIUS
            self.near(radius[[0, -1]], 1, 1e-9)
            self.assertLess(radius[1:-1].max(), 1.0)

    def test_leapfrog_error_is_second_order_and_bounded(self):
        coarse, fine = (
            np.abs(pendulum.scheme_energy_error("leapfrog", h=h)[1])
            for h in (0.05, 0.025)
        )
        self.near(coarse.max() / fine.max(), 4, 0.1)
        self.near(coarse[:200].max() / coarse.max(), 1, 0.01)


class NoteTests(Near):
    def test_sliding(self):
        self.near(36 / (0.5 * G), 7.34, 5e-3)

    def test_loop(self):
        self.near(np.degrees(bodies.loop_end(2.2)[1]), 143, 0.5)
        self.near([bodies.loop_force(0, 2.5), bodies.loop_force(pi, 2.5)], [6, 0], 1e-9)

    def test_rolling_and_rod(self):
        self.near([sqrt(8 * G / 3), sqrt(4 * G)], [5.11, 6.26], 5e-3)
        inertia, work, rust = 2 * 0.64 / 3, 2 * G * 0.4, 0.25 * pi
        self.near(
            [inertia, work, rust, work - rust],
            [0.427, 7.85, 0.79, 7.06],
            [5e-4] + [5e-3] * 3,
        )
        self.near(
            [sqrt(2 * (work - rust) / inertia), sqrt(2 * work / inertia)],
            [5.75, 6.07],
            5e-3,
        )

    def test_power(self):
        weight = 0.05 * 1500 * G
        self.near(
            [weight, weight + 600, 0.025 * (weight + 600)],
            [736, 1336, 33.4],
            [0.5, 0.5, 0.05],
        )
        self.near([33.4e3 / 12.5, 0.9 * 0.95 * 0.75], [2672, 0.64], [0.5, 5e-3])

    def test_ball(self):
        kinetic, potential, work = ball.energy_budget(ball.fly(45.0)[1])
        self.near([kinetic[0], work[-1]], [116, 68.4], [0.5, 0.05])
        self.near(kinetic + potential + work, kinetic[0], 2e-7)

    def test_schemes(self):
        euler = pendulum.scheme_energy_error("Euler")[1]
        self.near(1 + euler[-1], 15, 0.5)
        leapfrog = pendulum.scheme_energy_error("leapfrog")[1]
        self.near(np.abs(leapfrog).max(), 5e-3, 5e-4)
        runge = pendulum.scheme_energy_error("Runge-Kutta 4")[1]
        self.near(runge[-1], -1.4e-4, 5e-6)

    def test_exercises(self):
        self.near(2.5 / 1.962, 1.27, 5e-3)
        self.near(2 + 0.7, 2.7, 1e-12)
        self.near([1.5 * G, 1.5 * G / 0.7], [14.7, 21.0], 0.05)
        omega = 100 * pi
        self.near([omega, 2 * omega**2 / 1e3], [314.2, 197.4], 0.05)
        self.near(
            [omega**2 / 10, omega**2 / 20 / pi, omega / 5],
            [9870, 1571, 62.8],
            [1, 0.5, 0.05],
        )
        self.near(sqrt(2 * 3.986e14 / 6371e3), 11190, 5)


if __name__ == "__main__":
    unittest.main()
