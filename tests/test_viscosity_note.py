"""The viscosity script and every number quoted in the viscosity note."""

import importlib.util
import unittest
from math import erfc, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/plots/velocity_layers_viscosity/main.py"
spec = importlib.util.spec_from_file_location("velocity_layers_viscosity", PATH)
layers = importlib.util.module_from_spec(spec)
spec.loader.exec_module(layers)


class ScriptTests(unittest.TestCase):
    def test_startup_solves_the_diffusion_equation(self):
        y, t, dt = np.linspace(0, layers.GAP, 201), 0.1, 1e-5
        u = layers.couette_startup(y, t)
        rate = layers.couette_startup(y, t + dt) - layers.couette_startup(y, t - dt)
        curvature = (u[2:] - 2 * u[1:-1] + u[:-2]) / (y[1] - y[0]) ** 2
        np.testing.assert_allclose(
            rate[1:-1] / (2 * dt), layers.NU_WATER * curvature, atol=2e-3
        )
        self.assertAlmostEqual(u[0], 0, places=12)
        self.assertAlmostEqual(u[-1], layers.WALL_SPEED, places=12)

    def test_early_profile_matches_a_plate_in_unbounded_fluid(self):
        # Before the motion reaches the other plate: u = U erfc(d / sqrt(4 nu t)).
        t = 0.005
        for distance in (5e-5, 2e-4):
            u = layers.couette_startup(layers.GAP - distance, t)[0]
            exact = erfc(distance / sqrt(4 * layers.NU_WATER * t))
            self.assertAlmostEqual(u, exact, places=6)

    def test_layer_gradients(self):
        self.assertEqual(layers.interface_gradients([0, 5, 10], [0, 1, 2, 3]), [5, 5])
        self.assertEqual(layers.interface_gradients([0, 6], [0, 1, 5]), [2.4])


class NoteNumberTests(unittest.TestCase):
    def test_property_table(self):
        self.assertAlmostEqual(1.81e-5 / 1.204 * 1e5, 1.50, places=2)
        self.assertAlmostEqual(1.49 / 1260 * 1e3, 1.18, places=2)
        self.assertAlmostEqual(1e-3 / 1.81e-5, 55, delta=0.5)
        self.assertAlmostEqual(float(layers.air_viscosity(293.15)), 1.81e-5, 7)
        self.assertAlmostEqual(float(layers.water_viscosity(293.15)), 1.00e-3, 5)

    def test_bearing(self):
        speed = pi * 0.05 * 50
        rate = speed / 5e-5
        stress, area = 0.03 * rate, pi * 0.05 * 0.06
        self.assertAlmostEqual(speed, 7.85, places=2)
        self.assertAlmostEqual(rate / 1e5, 1.57, places=2)
        self.assertAlmostEqual(stress / 1e3, 4.71, places=2)
        self.assertAlmostEqual(area * 1e3, 9.42, places=2)
        self.assertAlmostEqual(stress * area, 44.4, places=1)
        self.assertAlmostEqual(stress * area * speed, 349, delta=0.5)
        self.assertAlmostEqual(area * 5e-5 * 1e6, 0.5, delta=0.05)  # millilitres

    def test_kinetic_estimate(self):
        mass = 28.96 * 1.6605e-27
        speed = sqrt(8 * 1.380649e-23 * 293.15 / (pi * mass))
        self.assertAlmostEqual(speed, 463, delta=0.5)
        self.assertAlmostEqual(0.5 * 1.204 * 463 * 6.6e-8 * 1e5, 1.8, delta=0.05)

    def test_temperature(self):
        ratio = layers.water_viscosity(273.15) / layers.water_viscosity(373.15)
        self.assertAlmostEqual(ratio, 6.3, delta=0.05)  # measured: 1.79/0.282 = 6.3
        self.assertAlmostEqual(1.792 / 0.282, ratio, delta=0.1)
        hot, cold = layers.air_viscosity(373.0), layers.air_viscosity(273.0)
        self.assertAlmostEqual(hot * 1e5, 2.17, places=2)
        self.assertAlmostEqual(hot / cold, 1.27, delta=5e-3)
        self.assertAlmostEqual(sqrt(373 / 273), 1.17, places=2)

    def test_startup(self):
        self.assertAlmostEqual(layers.couette_startup(5e-4, 0.12)[0], 0.31, places=2)
        self.assertLess(layers.couette_startup(8e-4, 0.005)[0], 0.05)
        self.assertAlmostEqual(layers.couette_startup(5e-4, 1.0)[0], 0.5, places=3)
        self.assertAlmostEqual(0.05**2 / 1e-6, 2500, delta=1e-6)
        self.assertAlmostEqual(2500 / 60, 42, delta=0.5)
        self.assertAlmostEqual(0.05**2 / 1.18e-3, 2.1, delta=0.05)

    def test_flow_curves(self):
        apparent = [float(layers.shear_stress(1, *law)) for _, *law in layers.FLUIDS]
        self.assertAlmostEqual(max(apparent) / min(apparent), 400, delta=10)
        same = [float(layers.shear_stress(100, *law)) for _, *law in layers.FLUIDS]
        self.assertLess(max(same) / min(same), 1.12)
        for rate, viscosity in ((1, 10), (100, 1)):
            self.assertAlmostEqual(10 * rate**-0.5, viscosity)

    def test_exercises(self):
        self.assertAlmostEqual(0.29 * 2 / 0.0005, 1160)
        self.assertAlmostEqual(998 * 0.08 * 0.025 / 1e-3, 1996)
        self.assertAlmostEqual(1260 * 0.08 * 0.025 / 1.49, 1.7, places=1)
        self.assertAlmostEqual(66e-9 / 0.01 * 1e6, 7, delta=0.5)


if __name__ == "__main__":
    unittest.main()
