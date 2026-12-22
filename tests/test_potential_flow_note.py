"""The potential-flow solver and every number quoted in the note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "potential_flow_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


flow = load("algorithms/potential_flow_superposition")
RHO = 1.225


class ScriptTests(unittest.TestCase):
    def test_velocity_is_the_derivative_of_the_potential(self):
        z, step = 1.3 + 0.9j, 1e-6
        slope = (
            flow.cylinder_potential(z + step, -3.0)
            - flow.cylinder_potential(z - step, -3.0)
        ) / (2 * step)
        self.assertAlmostEqual(slope, flow.cylinder_velocity(z, -3.0), places=8)

    def test_cylinder_is_a_streamline_and_force_matches_theorem(self):
        theta = np.linspace(0, 2 * np.pi, 720, endpoint=False)
        z = np.exp(1j * theta)
        for gamma in (0.0, -4.0, 3.0):
            psi = flow.cylinder_potential(z, gamma).imag
            np.testing.assert_allclose(psi, 0, atol=1e-12)
            pressure = -0.5 * np.abs(flow.cylinder_velocity(z, gamma)) ** 2
            force = -np.mean(pressure * z) * 2 * np.pi
            self.assertAlmostEqual(force.real, 0, places=10)
            self.assertAlmostEqual(force.imag, -gamma, places=10)

    def test_airfoil_pressure_gives_the_same_lift_and_no_drag(self):
        gamma = flow.kutta_circulation()
        beta = np.arcsin(flow.CENTRE.imag / flow.circle_radius())
        count = 40000
        edge = np.linspace(0, 2 * np.pi, count + 1) - beta
        middle = 0.5 * (edge[1:] + edge[:-1])
        z = flow.joukowski(flow.CENTRE + flow.circle_radius() * np.exp(1j * edge))
        cp = flow.airfoil_surface(middle, gamma)[1]
        chord = np.ptp(z.real)
        force = 1j * np.sum(cp * np.diff(z)) / chord * np.exp(-1j * flow.ALPHA)
        self.assertAlmostEqual(force.imag, flow.airfoil_lift(), places=3)
        self.assertAlmostEqual(force.real, 0, places=3)


class NoteNumberTests(unittest.TestCase):
    def test_tank(self):
        q = 0.5 * RHO * 100
        self.assertAlmostEqual(q, 61, delta=0.3)
        self.assertAlmostEqual(3 * q, 184, delta=0.5)
        self.assertAlmostEqual(1 - 4 * np.sin(np.radians(30)) ** 2, 0)

    def test_airfoil(self):
        radius = flow.circle_radius()
        self.assertAlmostEqual(radius, 1.103, places=3)
        beta = np.degrees(np.arcsin(flow.CENTRE.imag / radius))
        self.assertAlmostEqual(beta, 4.16, places=2)
        z = flow.airfoil_surface(np.linspace(0, 6.2832, 20001) + 1e-5, 0.0)[0]
        self.assertAlmostEqual(np.ptp(z.real), 4.034, places=3)
        lift = flow.airfoil_lift()
        self.assertAlmostEqual(lift, 1.21, places=2)
        self.assertAlmostEqual(lift * 1531.25, 1856, delta=1)
        self.assertAlmostEqual(lift * 1531.25 / RHO / 50, 30.3, places=1)
        self.assertAlmostEqual(2 * np.pi * np.sin(np.radians(1)), 0.11, places=2)

    def test_exercises(self):
        self.assertAlmostEqual(2 / (2 * np.pi * 5), 0.0637, places=4)
        angle = np.degrees(np.arcsin(20 / (4 * np.pi * 5)))
        self.assertAlmostEqual(angle, 18.6, places=1)
        bottom = 20 + 20 / np.pi
        self.assertAlmostEqual(bottom, 26.4, places=1)
        self.assertAlmostEqual(1 - (bottom / 10) ** 2, -5.95, places=2)
        self.assertAlmostEqual(400 / (100 * np.pi), 1.27, places=2)


if __name__ == "__main__":
    unittest.main()
