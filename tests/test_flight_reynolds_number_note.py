"""Check the numbers in the note on the Reynolds number in flight."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_reynolds", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


flyers = load("plots/airplane_reynolds_number_scale")
section = load("algorithms/airplane_thin_airfoil_and_polar")

G, R, GAMMA = 9.80665, 287.053, 1.4


def atmosphere(height):
    """Temperature, density, viscosity of the standard atmosphere up to 11 km."""
    t = 288.15 - 0.0065 * height
    p = 101325 * (t / 288.15) ** (G / (R * 0.0065))
    mu = 1.458e-6 * t**1.5 / (t + 110.4)
    return t, p / (R * t), mu


def drag(re, **kwargs):
    return section.section_drag("2412", kwargs.pop("alpha", 4), re, **kwargs)


class ScaleTest(unittest.TestCase):
    def test_light_aircraft(self):
        re = 55 * 1.5 / 1.46e-5
        self.assertAlmostEqual(re / 1e6, 5.6, delta=0.06)
        self.assertAlmostEqual(5 / np.sqrt(re), 0.002, delta=2e-4)
        self.assertAlmostEqual(5 / np.sqrt(110), 0.5, delta=0.03)
        self.assertAlmostEqual(5 / np.sqrt(2.9e7), 0.001, delta=1e-4)

    def test_flyers(self):
        ranges = {name: (low, high) for name, low, high in flyers.flyer_ranges()}
        for name, low, high in (
            ("Fruit fly", 80, 160),
            ("Honeybee", 1000, 1400),
            ("Sparrow", 27e3, 41e3),
            ("Pigeon", 68e3, 140e3),
            ("Model glider", 110e3, 210e3),
            ("Sailplane", 1.1e6, 2.7e6),
            ("Light aircraft", 2.7e6, 6.2e6),
            ("Airliner, cruise 11 km", 28e6, 32e6),
        ):
            got = ranges[name]
            self.assertAlmostEqual(got[0] / low, 1, delta=0.035)
            self.assertAlmostEqual(got[1] / high, 1, delta=0.035)

    def test_atmosphere(self):
        for height, row in (
            (0, (288.15, 1.225, 1.789, 1.461)),
            (3000, (268.65, 0.909, 1.694, 1.863)),
            (5000, (255.65, 0.736, 1.628, 2.212)),
            (11000, (216.65, 0.364, 1.422, 3.906)),
        ):
            t, rho, mu = atmosphere(height)
            got = t, rho, mu * 1e5, mu / rho * 1e5
            for value, expected in zip(got, row, strict=True):
                self.assertAlmostEqual(value / expected, 1, delta=1e-3)
        self.assertAlmostEqual(3.906 / 1.461, 2.7, delta=0.03)
        self.assertAlmostEqual(0.364 / 1.225, 0.30, delta=0.003)


class BoundaryLayerTest(unittest.TestCase):
    def test_race(self):
        for re, x in ((1e7, 0.09), (1e6, 0.24)):
            upper = drag(re)[2]
            self.assertAlmostEqual(upper["x_transition"], x, delta=0.005)
            self.assertAlmostEqual(upper["x_laminar_separation"], 0.34, delta=0.005)
            self.assertFalse(upper["bubble"])
        self.assertTrue(drag(2e5)[2]["bubble"])
        crossing = section.crossover_reynolds("2412", 4)
        self.assertAlmostEqual(crossing / 1e5, 4.6, delta=0.05)

    def test_trip(self):
        clean = drag(1e6, alpha=2)[1]
        tripped = drag(1e6, alpha=2, trip=0.05)[1]
        self.assertAlmostEqual(clean, 0.0077, delta=6e-5)
        self.assertAlmostEqual(tripped, 0.0116, delta=6e-5)
        self.assertAlmostEqual(tripped / clean, 1.5, delta=0.01)

    def test_plate(self):
        for law, value in (
            (flyers.cf_laminar, 0.00056),
            (flyers.cf_turbulent, 0.0033),
            (flyers.cf_transitional, 0.0030),
        ):
            self.assertAlmostEqual(float(law(5.6e6)) / value, 1, delta=0.01)
        self.assertAlmostEqual(0.00056 / 0.0030, 1 / 5, delta=0.015)

    def test_section_drag(self):
        low, high = drag(1e6)[1], drag(1e7)[1]
        self.assertAlmostEqual(low, 0.0088, delta=5e-5)
        self.assertAlmostEqual(high, 0.0067, delta=5e-5)
        self.assertAlmostEqual(1 - high / low, 0.25, delta=0.02)


class WindTunnelTest(unittest.TestCase):
    def test_model(self):
        full = 55 * 1.5 / 1.46e-5
        model, real = drag(full / 10)[1], drag(full)[1]
        self.assertAlmostEqual(model, 0.0097, delta=5e-5)
        self.assertAlmostEqual(real, 0.0072, delta=5e-5)
        self.assertAlmostEqual(model / real, 1.35, delta=0.005)
        self.assertAlmostEqual(550 / 340.3, 1.6, delta=0.02)

    def test_cold_nitrogen(self):
        gas = 296.8
        for t, p, rho, speed, mu, re in (
            (300, 1.013e5, 1.14, 275, 1.79, 2.6),
            (300, 4.5e5, 5.05, 275, 1.79, 11.7),
            (115, 4.5e5, 13.2, 171, 0.78, 43),
        ):
            viscosity = 1.663e-5 * (t / 273) ** 1.5 * (273 + 107) / (t + 107)
            density = p / (gas * t)
            v = 0.78 * np.sqrt(1.4 * gas * t)
            self.assertAlmostEqual(density / rho, 1, delta=0.005)
            self.assertAlmostEqual(v, speed, delta=0.6)
            self.assertAlmostEqual(viscosity * 1e5, mu, delta=0.005)
            got = density * v * 0.15 / viscosity / 1e6
            self.assertAlmostEqual(got / re, 1, delta=0.015)

    def test_first_cell(self):
        re, speed, nu = 2.94e7, 230, 3.906e-5
        friction_speed = speed * np.sqrt(0.0592 / re**0.2 / 2)
        self.assertAlmostEqual(nu / friction_speed * 1e6, 5.5, delta=0.3)


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        airliner = 230 * 5 / 3.906e-5
        pigeon = 10 * 0.10 / 1.461e-5
        self.assertAlmostEqual(airliner / 1e7, 2.9, delta=0.05)
        self.assertAlmostEqual(pigeon / 1e4, 6.8, delta=0.05)
        self.assertAlmostEqual(airliner / pigeon, 430, delta=1)
        sound = np.sqrt(1.4 * 287 * 216.65)
        self.assertAlmostEqual(sound, 295, delta=0.5)
        self.assertAlmostEqual(230 / sound, 0.78, delta=0.001)
        x = 5e5 * 1.46e-5 / 60
        self.assertAlmostEqual(x, 0.12, delta=0.002)
        self.assertAlmostEqual(5 * x / np.sqrt(5e5) * 1e3, 0.86, delta=0.005)
        self.assertAlmostEqual(x / 1.5, 0.08, delta=0.002)
        ground = np.sqrt(1.4 * 287 * 288.15)
        self.assertAlmostEqual(0.3 * ground, 102, delta=0.2)
        self.assertAlmostEqual((60 / ground) ** 2 / 2, 0.016, delta=5e-4)
        drone = 12 * 0.10 / 1.46e-5
        self.assertAlmostEqual(drone / 1e4, 8.2, delta=0.03)
        self.assertAlmostEqual(drone * 1e-6 / 0.30, 0.27, delta=0.005)
        mars = 0.02 * 150 * 0.10 / 1.1e-5
        self.assertAlmostEqual(mars / 1e4, 2.7, delta=0.03)


if __name__ == "__main__":
    unittest.main()
