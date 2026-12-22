"""Check the numbers in the note on car design and manufacturing."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_cd", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


car = load("algorithms/car_road_load_and_quarter_car")

G = 9.81
KMH = 1 / 3.6


class AirTest(unittest.TestCase):
    def test_package(self):
        self.assertAlmostEqual(0.15 / 2.2, 0.07, delta=0.002)
        self.assertAlmostEqual(0.28 * (2.2 + 0.15), 0.66, delta=0.003)

    def test_one_count(self):
        count = car.aero_force(120 * KMH) / 300
        self.assertAlmostEqual(count, 1.5, delta=0.005)
        self.assertAlmostEqual(10 * count * 1e5 / 3.6e6, 0.4, delta=0.02)

    def test_coastdown(self):
        expected = {
            "calm": (147, 0.660),
            "uphill": (177, 0.660),
            "downhill": (118, 0.661),
            "headwind": (161, 0.736),
            "tailwind": (136, 0.585),
        }
        areas = {}
        for name, case in car.COASTDOWN_CASES:
            key = next(k for k in expected if k in name)
            f0, area = car.fit_coastdown(*car.coastdown(noise=0.03, **case))
            areas[key] = area
            self.assertAlmostEqual(f0, expected[key][0], delta=0.6)
            self.assertAlmostEqual(area, expected[key][1], delta=1e-3)
        mean = (areas["headwind"] + areas["tailwind"]) / 2
        self.assertAlmostEqual(mean, 0.660, delta=1e-3)
        error = areas["headwind"] / 0.660 - 1
        self.assertAlmostEqual(error, 0.11, delta=0.007)
        self.assertAlmostEqual((areas["headwind"] - 0.660) / 2.2e-3, 34, delta=1)


class CrashTest(unittest.TestCase):
    def test_by_hand(self):
        speed = 56 * KMH
        self.assertAlmostEqual(0.5 * 1500 * speed**2 / 1e3, 182, delta=0.6)
        mean = speed**2 / 1.2
        self.assertAlmostEqual(mean, 202, delta=0.5)
        self.assertAlmostEqual(mean / G, 21, delta=0.5)

    def test_two_fronts(self):
        for front, length, peak in (
            (car.STAGED_FRONT, 0.61, 33),
            (car.WEAK_FRONT, 0.69, 149.5),
        ):
            t, crush, body, occupant, _ = car.crash(front)
            self.assertAlmostEqual(crush.max(), length, delta=0.006)
            self.assertAlmostEqual(body.max() / G, peak, delta=0.5)
            self.assertAlmostEqual(occupant.max() / G, 24, delta=0.6)
            self.assertLess(t[crush.argmax()], 0.1)
        *_, room = car.crash(car.STAGED_FRONT)
        self.assertAlmostEqual(room.max(), 0.45, delta=0.005)
        x = np.linspace(0, 0.55, 1001)
        easy = np.trapezoid(np.interp(x, *car.WEAK_FRONT), x)
        self.assertAlmostEqual(easy / 1e3, 51, delta=0.5)


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        self.assertAlmostEqual(0.80 / 1.225, 0.653, delta=5e-4)
        root = np.sqrt(0.40 / 150)
        self.assertAlmostEqual(root, 0.05164, delta=1e-5)
        fast, slow = 100 * KMH * root, 90 * KMH * root
        self.assertAlmostEqual(fast, 1.434, delta=1e-3)
        self.assertAlmostEqual(slow, 1.291, delta=1e-3)
        angle = np.arctan(fast) - np.arctan(slow)
        self.assertAlmostEqual(angle, 0.0502, delta=1e-4)
        self.assertAlmostEqual(angle / (np.sqrt(60) / 1550), 10.0, delta=0.06)

        drop = car.aero_force(120 * KMH) / 6
        self.assertAlmostEqual(5 * drop, 374, delta=0.5)
        saved = drop * 1e5 / 3.6e6
        self.assertAlmostEqual(saved, 2.1, delta=0.03)
        self.assertAlmostEqual(4 * saved, 8.3, delta=0.05)
        self.assertAlmostEqual(4 * saved / 0.88, 9.5, delta=0.05)

        wind = 4 * 100 * KMH
        self.assertAlmostEqual(wind, 111, delta=0.2)
        self.assertAlmostEqual(wind / 340, 0.33, delta=0.004)

        q = 0.5 * 1.225 * (200 * KMH) ** 2
        self.assertAlmostEqual(q, 1890, delta=1)
        self.assertAlmostEqual(0.30 * q * 2, 1134, delta=1)
        self.assertAlmostEqual(0.30 * q * 2 / G, 116, delta=0.5)
        self.assertAlmostEqual(0.03 * q * 2, 113, delta=0.5)
        self.assertAlmostEqual(0.03 * q * 2 * 200 * KMH / 1e3, 6.3, delta=0.01)
        self.assertAlmostEqual(0.30 * q * 2 / 16, 71, delta=0.2)

        self.assertAlmostEqual((64 / 56) ** 2, 1.31, delta=0.005)
        self.assertAlmostEqual(0.61 * (64 / 56) ** 2, 0.80, delta=0.005)


if __name__ == "__main__":
    unittest.main()
