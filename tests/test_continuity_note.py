"""The mass-conservation script and every number quoted in the continuity note."""

import importlib.util
import unittest
from math import e, exp, pi
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "continuity_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mass = load("plots/mass_conservation_examples")
pipe = load("plots/flow_rate_pipe")


class ScriptTests(unittest.TestCase):
    def test_nozzle_flow_is_divergence_free_and_follows_the_wall(self):
        step = 1e-5
        for x in (0.1, 0.15, 0.2):
            r = 0.6 * mass.nozzle_radius(x)
            du_dx = (
                mass.nozzle_velocity(x + step, r)[0]
                - mass.nozzle_velocity(x - step, r)[0]
            ) / (2 * step)
            outer = (r + step) * mass.nozzle_velocity(x, r + step)[1]
            inner = (r - step) * mass.nozzle_velocity(x, r - step)[1]
            divergence = du_dx + (outer - inner) / (2 * step * r)
            self.assertAlmostEqual(divergence / du_dx, 0, places=4)

    def test_parcels(self):
        corners = (np.array([0.5, 1.5, 1.5, 0.5]), np.array([0.5, 0.5, 1.5, 1.5]))
        area = mass.polygon_area(*mass.deform(corners, 1.0, True))
        self.assertAlmostEqual(area, 1, places=12)
        area = mass.polygon_area(*mass.deform(corners, 1.0, False))
        self.assertAlmostEqual(area, e, places=12)

    def test_flow_rate_rejects_impossible_radius(self):
        with self.assertRaises(ValueError):
            pipe.flow_rate(-0.1, 2.0)
        area, q = pipe.flow_rate(0.1, 2.0)
        self.assertAlmostEqual(area, 0.0314, places=4)
        self.assertAlmostEqual(q, 0.0628, places=4)


class NoteNumberTests(unittest.TestCase):
    def test_nozzle(self):
        self.assertAlmostEqual(float(mass.nozzle_velocity(0.3, 0)[0]), 12.5)
        q = pi / 4 * 0.1**2 * 2
        self.assertAlmostEqual(q, 0.0157, places=4)
        self.assertAlmostEqual(pi / 4 * 0.04**2 * 12.5, q)
        self.assertAlmostEqual(998 * q, 15.7, places=1)
        self.assertAlmostEqual(1 - exp(-1), 0.63, places=2)
        self.assertAlmostEqual(0.5 * 0.3**2, 0.045)

    def test_piston(self):
        self.assertAlmostEqual(mass.piston_density(0.2), 2.4)
        self.assertAlmostEqual(2.4 * 0.5 / 0.1, 12)
        self.assertAlmostEqual(12 / (1.2 * 0.5 / 0.2), 4)
        slope = (mass.piston_density(0.2 + 1e-6) - mass.piston_density(0.2)) / 1e-6
        self.assertAlmostEqual(slope, 12, places=3)

    def test_exercises(self):
        q = 5e-3 / 60
        self.assertAlmostEqual(q * 1e5, 8.33, places=2)
        self.assertAlmostEqual(q / (pi / 4 * 0.025**2), 0.170, places=3)
        self.assertAlmostEqual(q / 5e-4, 0.167, places=3)
        count = q / 5e-4 / (pi / 4 * 8e-6**2)
        self.assertAlmostEqual(count / 1e9, 3.3, places=1)
        self.assertLess(20 / (1.4 * 287 * 300) ** 0.5, 0.06)


if __name__ == "__main__":
    unittest.main()
