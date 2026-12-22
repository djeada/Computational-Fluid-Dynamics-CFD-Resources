"""Check the numbers in the note on aircraft design and manufacturing."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_ac", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ac = load("plots/aircraft_design_constraint_diagram")

G = 9.81


class WeightTest(unittest.TestCase):
    def test_fuel(self):
        cruise = np.exp(-5e6 * 1.6e-5 * G / (230 * 17))
        self.assertAlmostEqual(cruise, 0.818, delta=5e-4)
        mission = cruise * 0.970 * 0.985 * 0.995
        self.assertAlmostEqual(mission, 0.778, delta=5e-4)
        self.assertAlmostEqual(1.06 * (1 - mission), 0.236, delta=5e-4)
        self.assertAlmostEqual(ac.fuel_fraction(), 1.06 * (1 - mission), places=9)

    def test_iteration(self):
        self.assertAlmostEqual(ac.empty_fraction(50e3), 0.508, delta=5e-4)
        weight, history = ac.takeoff_weight()
        self.assertAlmostEqual(history[1], 60500, delta=50)
        self.assertAlmostEqual(history[2], 59200, delta=50)
        self.assertAlmostEqual(history[3], 59300, delta=50)
        self.assertAlmostEqual(weight, 59300, delta=50)
        empty = ac.empty_fraction(weight) * weight
        fuel = ac.fuel_fraction() * weight
        self.assertAlmostEqual(empty, 29800, delta=50)
        self.assertAlmostEqual(fuel, 14000, delta=50)
        self.assertAlmostEqual(ac.PAYLOAD + fuel + empty, weight, delta=2)

    def test_sensitivity(self):
        base, _ = ac.takeoff_weight()
        for distance, tonnes in ((9e6, 100), (12e6, 171)):
            heavy, _ = ac.takeoff_weight(fuel=ac.fuel_fraction(distance))
            self.assertAlmostEqual(heavy / 1e3, tonnes, delta=0.5)
        with self.assertRaises(ValueError):
            ac.takeoff_weight(fuel=ac.fuel_fraction(13e6, 15.0))
        more, _ = ac.takeoff_weight(payload=ac.PAYLOAD + 1000)
        self.assertAlmostEqual((more - base) / 1000, 3.4, delta=0.05)
        fat, _ = ac.takeoff_weight(empty_factor=1.05)
        self.assertAlmostEqual((fat - base) / 1e3, 5.5, delta=0.05)
        self.assertAlmostEqual(0.05 * 29.8, 1.5, delta=0.02)
        slick, _ = ac.takeoff_weight(fuel=ac.fuel_fraction(lift_to_drag=18.0))
        self.assertAlmostEqual((base - slick) / 1e3, 1.8, delta=0.05)


class ConstraintTest(unittest.TestCase):
    def test_corner(self):
        loading, thrust, _ = ac.design_point()
        self.assertAlmostEqual(loading, 2327, delta=1)
        self.assertAlmostEqual(thrust, 0.221, delta=5e-4)
        weight = 10e3 * G
        self.assertAlmostEqual(weight / loading, 42, delta=0.3)
        self.assertAlmostEqual(thrust * weight / 1e3, 21.7, delta=0.05)
        climb = ac.climb_constraint(loading)
        self.assertAlmostEqual(1 - climb / thrust, 0.12, delta=0.005)

    def test_limit_load(self):
        pounds = 59297 / 0.45359
        self.assertAlmostEqual(pounds, 131e3, delta=500)
        self.assertLess(2.1 + 24000 / (pounds + 10000), 2.5)

    def test_specific_stiffness(self):
        for rho, modulus in ((2780, 73), (2810, 72), (4430, 114), (7800, 205)):
            self.assertAlmostEqual(modulus * 1e3 / rho, 26, delta=0.5)
        self.assertAlmostEqual(50e3 / 1600, 31, delta=0.3)
        self.assertAlmostEqual(70e3 / 1600, 44, delta=0.3)


class ExerciseTest(unittest.TestCase):
    def test_range(self):
        scale = 230 / (1.6e-5 * G)
        self.assertAlmostEqual(scale / 1e6, 1.465, delta=5e-4)
        self.assertAlmostEqual(scale * 18 * np.log(70 / 55) / 1e3, 6360, delta=5)
        ratio = np.exp(6e6 / (scale * 18))
        self.assertAlmostEqual(ratio, 1.255, delta=6e-4)
        self.assertAlmostEqual(70e3 * (1 - 1 / ratio), 14200, delta=50)

    def test_best_loading(self):
        q = 0.5 * 0.38 * 230**2
        self.assertAlmostEqual(q, 10050, delta=2)
        loading = q * np.sqrt(0.020 / 0.0442)
        self.assertAlmostEqual(loading, 6760, delta=5)
        thrust = 2 * np.sqrt(0.020 * 0.0442)
        self.assertAlmostEqual(thrust, 0.0595, delta=5e-5)
        self.assertAlmostEqual(q * 0.020 / loading + 0.0442 * loading / q, thrust)
        self.assertAlmostEqual(1 / thrust, 16.8, delta=0.05)

    def test_induced_drag(self):
        nine, eleven = (0.25 / (np.pi * 0.8 * ar) for ar in (9, 11))
        self.assertAlmostEqual(nine, 0.0111, delta=5e-5)
        self.assertAlmostEqual(eleven, 0.0090, delta=5e-5)
        self.assertAlmostEqual(1 - eleven / nine, 0.18, delta=0.003)

    def test_fatigue(self):
        self.assertAlmostEqual(4**10 / 2, 5.2e5, delta=5e3)
        self.assertAlmostEqual((1 / 0.9) ** 10, 2.9, delta=0.04)
        self.assertAlmostEqual(4**10 / 2 / 0.9**10 / 1e6, 1.5, delta=0.01)

    def test_better_engines(self):
        exponent = 5e6 * 1.6e-5 * G / (230 * 17)
        self.assertAlmostEqual(exponent, 0.2007, delta=5e-5)
        self.assertAlmostEqual(0.9 * exponent, 0.1806, delta=6e-5)
        cruise = np.exp(-0.9 * exponent)
        self.assertAlmostEqual(cruise, 0.835, delta=5e-4)
        mission = cruise * 0.970 * 0.985 * 0.995
        self.assertAlmostEqual(mission, 0.794, delta=5e-4)
        fuel = 1.06 * (1 - mission)
        self.assertAlmostEqual(fuel, 0.219, delta=6e-4)
        weight, history = ac.takeoff_weight(fuel=fuel, guess=59300)
        self.assertAlmostEqual(history[1], 55700, delta=70)
        self.assertAlmostEqual(history[2], 56100, delta=70)
        self.assertAlmostEqual(weight, 56100, delta=70)
        self.assertAlmostEqual(fuel * weight / 1e3, 12.3, delta=0.05)
        self.assertAlmostEqual(1 - fuel * weight / 13967, 0.12, delta=0.005)


if __name__ == "__main__":
    unittest.main()
