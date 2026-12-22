"""The wave relations and every number quoted in the speed-of-sound note."""

import importlib.util
import unittest
from math import asin, degrees, radians, sin, sqrt, tan
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/plots/sound_and_mach_number/main.py"
spec = importlib.util.spec_from_file_location("sound_and_mach_number", PATH)
sound = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sound)


def speed(temperature, gamma=1.4, gas_constant=287.0):
    return sqrt(gamma * gas_constant * temperature)


class NoteNumberTests(unittest.TestCase):
    def test_speeds_of_sound(self):
        self.assertAlmostEqual(speed(293.15, 1.0), 290, delta=0.5)
        self.assertAlmostEqual(speed(293.15), 343, delta=0.5)
        self.assertAlmostEqual(1 - 1 / sqrt(1.4), 0.15, delta=0.006)
        self.assertAlmostEqual(speed(288.15), 340.3, delta=0.05)
        self.assertAlmostEqual(speed(216.65), 295.0, delta=0.05)
        self.assertAlmostEqual(speed(293.15, 5 / 3, 2077.0), 1007, delta=0.6)
        self.assertAlmostEqual(sqrt(1.4 / 3), 0.683, places=3)

    def test_pressure_steps(self):
        self.assertAlmostEqual(1.225 * 340.3, 417, delta=0.5)
        self.assertAlmostEqual(0.5 * 1.225, 0.6, delta=0.05)
        self.assertAlmostEqual(1000 * 1480 / 1e6, 1.5, delta=0.05)

    def test_mach_numbers(self):
        self.assertAlmostEqual(250 / speed(216.65), 0.85, places=2)
        self.assertAlmostEqual(250 / speed(288.15), 0.73, delta=0.006)
        self.assertAlmostEqual(130 / 3.6 / speed(288.15), 0.11, places=2)
        self.assertAlmostEqual(0.3 * speed(288.15), 100, delta=3)

    def test_mach_angles(self):
        quoted = {1.2: 56.4, 1.5: 41.8, 2: 30.0, 3: 19.5, 5: 11.5}
        for mach, angle in quoted.items():
            self.assertAlmostEqual(degrees(sound.mach_angle(mach)), angle, delta=0.05)

    def test_sonic_boom_along_two_routes(self):
        distance, delay = sound.boom()
        self.assertAlmostEqual(distance, 3354, delta=0.5)
        self.assertAlmostEqual(delay, 6.58, places=2)
        angle = asin(1 / 1.5)
        lead = 3000 * tan(angle)
        path = 3000 / sin(radians(90) - angle)
        self.assertAlmostEqual(lead, 2683, delta=0.5)
        self.assertAlmostEqual(lead / 510, 5.26, places=2)
        self.assertAlmostEqual(path, 4025, delta=0.5)
        self.assertAlmostEqual(path / 340, 11.84, places=2)
        self.assertAlmostEqual(path / 340 - lead / 510, delay, places=9)

    def test_compressibility_table(self):
        quoted = {0.1: (0.50, 0.25), 0.2: (2.01, 1.00), 0.3: (4.56, 2.27)}
        quoted[0.5] = (12.97, 6.41)
        for mach, (density, pressure) in quoted.items():
            self.assertAlmostEqual(100 * sound.density_rise(mach), density, 2)
            missed = 100 * (sound.pressure_factor(mach) - 1)
            self.assertAlmostEqual(missed, pressure, delta=0.006)
            series = 100 * (mach**2 / 4 + 0.6 / 24 * mach**4)
            self.assertAlmostEqual(series, missed, delta=0.01)

    def test_exercises(self):
        self.assertAlmostEqual(9 * speed(288.15), 3060, delta=5)
        self.assertAlmostEqual(speed(258.15), 322.1, delta=0.05)
        self.assertAlmostEqual(9 * speed(258.15), 2900, delta=5)
        self.assertAlmostEqual(1 / sin(radians(40)), 1.556, places=3)
        self.assertAlmostEqual(1.5557 * 340.3, 529, delta=0.5)
        for mach, error in ((0.3, 1.1), (0.5, 3.2), (0.8, 8.2)):
            excess = 100 * (sqrt(sound.pressure_factor(mach)) - 1)
            self.assertAlmostEqual(excess, error, delta=0.06)
        self.assertAlmostEqual(sound.pressure_factor(0.8), 1.1704, places=4)
        mach = sqrt(5 * (1.01**0.4 - 1))
        self.assertAlmostEqual(mach, 0.141, places=3)
        static = 293.15 / (1 + 0.2 * mach**2)
        self.assertAlmostEqual(static, 292.0, delta=0.05)
        self.assertAlmostEqual(speed(static), 342.5, delta=0.05)
        self.assertAlmostEqual(mach * speed(static), 48, delta=0.5)
        self.assertAlmostEqual(sound.boom(2, 1e4, 320)[1], 27.1, delta=0.05)
        self.assertAlmostEqual(sound.boom(1000, 1e4, 320)[1], 31, delta=0.3)


if __name__ == "__main__":
    unittest.main()
