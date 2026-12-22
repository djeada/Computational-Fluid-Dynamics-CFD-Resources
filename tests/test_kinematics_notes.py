"""Particle paths, fluid elements and the numbers in the two kinematics notes."""

import importlib.util
import unittest
from math import exp, log, pi
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/plots/eulerian_lagrangian_flows/main.py"
spec = importlib.util.spec_from_file_location("eulerian_lagrangian_flows", PATH)
flow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(flow)


class ScriptTests(unittest.TestCase):
    def test_double_gyre_is_divergence_free_and_closed(self):
        h, t = 1e-5, 0.3
        x, y = np.array([0.3, 1.1, 1.7]), np.array([0.2, 0.5, 0.9])
        ux = flow.double_gyre_velocity(x + h, y, t)[0]
        ux = ux - flow.double_gyre_velocity(x - h, y, t)[0]
        vy = flow.double_gyre_velocity(x, y + h, t)[1]
        vy = vy - flow.double_gyre_velocity(x, y - h, t)[1]
        np.testing.assert_allclose(ux + vy, 0, atol=1e-9)
        walls = flow.double_gyre_velocity(np.array([0.0, 2.0]), 0.4, t)[0]
        np.testing.assert_allclose(walls, 0, atol=1e-12)

    def test_runge_kutta_is_fourth_order(self):
        def end(steps):
            x, y, dt = np.array([0.4]), np.array([0.3]), 1 / steps
            for n in range(steps):
                x, y = flow.rk4_step(x, y, n * dt, dt, flow.double_gyre_velocity)
            return x[0]

        exact = end(5120)
        self.assertAlmostEqual(
            log((end(160) - exact) / (end(320) - exact), 2), 4, delta=0.4
        )

    def test_particles_stay_in_the_box_and_some_change_sides(self):
        paths = flow.compute_lagrangian_trajectories()
        self.assertTrue(((paths >= 0) & (paths <= [2, 1])).all())
        crossed = [(p[:, 0] < 1).any() and (p[:, 0] > 1).any() for p in paths]
        self.assertGreater(sum(crossed), 0)

    def test_lines_solve_their_equations(self):
        now, omega = 12.5, 2 * pi / 10
        _, (px, py), (sx, sy) = flow.gusty_wind_lines(now)
        # March each puff with small steps and compare with the closed form.
        dt = 1e-3
        for index in (0, 100, 250):
            release = np.linspace(0, now, 300)[index]
            times = np.arange(release, now, dt) + dt / 2
            self.assertAlmostEqual(sy[index], (2 * np.cos(omega * times)).sum() * dt, 2)
            self.assertAlmostEqual(sx[index], 2 * (now - release), places=9)
        # The first puff is on both lines.
        self.assertAlmostEqual(px[-1], sx[0])
        self.assertAlmostEqual(py[-1], sy[0])

    def test_elements(self):
        square = np.array([[1.0, 0.0], [0.0, 1.0]])
        for gradient in (
            [[0.5, 0], [0, -0.5]],
            [[0, 0.5], [-0.5, 0]],
            [[0, 1], [0, 0]],
        ):
            after = flow.deform(square, gradient, 0.9)
            self.assertAlmostEqual(np.linalg.det(after), 1, places=12)
        sheared = flow.deform(np.array([[0.0, 1.0]]), [[0, 1], [0, 0]], 0.9)
        np.testing.assert_allclose(sheared, [[0.9, 1.0]])


class NoteNumberTests(unittest.TestCase):
    def test_mast_and_balloon(self):
        T, h = flow.air_temperature, 1e-4
        local = (T(60, 30 + h) - T(60, 30 - h)) / (2 * h)
        total = (T(60 + 2 * h, 30 + h) - T(60 - 2 * h, 30 - h)) / (2 * h)
        self.assertAlmostEqual(local, -0.02, places=6)
        self.assertAlmostEqual(total, 0.38, places=6)
        self.assertAlmostEqual(T(60, 30), 17.4, places=9)

    def test_nozzle(self):
        self.assertAlmostEqual(20 / 0.2 * 20, 2000)
        self.assertGreater(2000 / 9.81, 200)
        time = log(3) / 100
        self.assertAlmostEqual(time, 0.011, places=3)
        self.assertAlmostEqual(20 / time, 1820, delta=5)
        # X(t) = 0.1 (e^{100 t} - 1) covers the 0.2 m in that time.
        self.assertAlmostEqual(0.1 * (exp(100 * time) - 1), 0.2)
        # Bernoulli gives the same pressure drop as rho a on average.
        self.assertAlmostEqual(0.6 * (30**2 - 10**2), 2400 * 0.2)

    def test_gusty_wind(self):
        self.assertAlmostEqual(2 * pi / 10, 0.628, places=3)
        self.assertAlmostEqual(2 / 0.6283, 3.2, places=1)
        stream, _, streak = flow.gusty_wind_lines(12.5)
        self.assertAlmostEqual(abs(stream[1]).max(), 0, places=9)
        self.assertAlmostEqual(streak[1].max(), 6.4, delta=0.05)

    def test_strain_and_vorticity(self):
        self.assertAlmostEqual(exp(0.45), 1.57, places=2)
        self.assertAlmostEqual(exp(-0.45), 0.64, places=2)
        self.assertAlmostEqual(1e4 / 2 / (2 * pi), 800, delta=5)
        self.assertAlmostEqual(2 * 80 / 50, 3.2)
        self.assertAlmostEqual(80 * 50 / 500, 8)
        values, vectors = np.linalg.eigh([[0, 0.5], [0.5, 0]])
        np.testing.assert_allclose(values, [-0.5, 0.5])
        self.assertAlmostEqual(abs(vectors[0, 1] / vectors[1, 1]), 1)

    def test_free_vortex_does_not_turn_a_paddle(self):
        def field(x, y):
            r2 = x * x + y * y
            return -y / r2, x / r2

        h = 1e-5
        dv = (field(1 + h, 0.5)[1] - field(1 - h, 0.5)[1]) / (2 * h)
        du = (field(1, 0.5 + h)[0] - field(1, 0.5 - h)[0]) / (2 * h)
        self.assertAlmostEqual(dv - du, 0, places=8)

    def test_exercise_field(self):
        x, y = 1.0, 2.0
        self.assertEqual((2 * x**3, 2 * x**2 * y, -2 * y), (2, 4, -4))
        self.assertAlmostEqual(-0.1 + 2 * 0.5, 0.9)
        self.assertAlmostEqual(-0.1 - 0.5, -0.6)


if __name__ == "__main__":
    unittest.main()
