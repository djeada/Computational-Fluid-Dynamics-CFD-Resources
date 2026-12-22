"""Check the numbers in the note on inertial navigation."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_ins", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ins = load("algorithms/ins_dead_reckoning_errors")

G, R = 9.81, 6.371e6
HOUR = np.radians(1) / 3600
EPS = 0.01 * HOUR
EARTH = 7.292e-5


def product(p, q):
    a, b = p[1:], q[1:]
    return np.r_[p[0] * q[0] - a @ b, p[0] * b + q[0] * a + np.cross(a, b)]


class SensorTest(unittest.TestCase):
    def test_tilt(self):
        leak = G * np.sin(np.radians(0.05))
        self.assertAlmostEqual(leak, 0.0086, delta=5e-5)
        self.assertAlmostEqual(0.5 * leak * 600**2, 1500, delta=50)

    def test_ring_laser(self):
        area = np.sqrt(3) / 4 * 0.1**2
        self.assertAlmostEqual(area, 4.33e-3, delta=1e-5)
        factor = 4 * area / (633e-9 * 0.3)
        self.assertAlmostEqual(factor, 9.12e4, delta=50)
        self.assertAlmostEqual(factor * np.radians(1), 1600, delta=10)
        self.assertAlmostEqual(factor * EARTH, 6.6, delta=0.06)
        self.assertAlmostEqual(2 * factor * EARTH, 13.3, delta=0.02)

    def test_two_turns(self):
        c = np.sqrt(0.5)
        about_x, about_y = np.array([c, c, 0, 0]), np.array([c, 0, c, 0])
        one, two = product(about_x, about_y), product(about_y, about_x)
        np.testing.assert_allclose(one, [0.5, 0.5, 0.5, 0.5])
        np.testing.assert_allclose(two, [0.5, 0.5, 0.5, -0.5])
        self.assertAlmostEqual(np.degrees(2 * np.arccos(0.5)), 120)


class GrowthTest(unittest.TestCase):
    bias = 50e-6 * G

    def test_flat_earth(self):
        self.assertAlmostEqual(self.bias, 4.9e-4, delta=1e-6)
        self.assertAlmostEqual(360 / 0.01 / 24 / 365, 4, delta=0.2)
        self.assertAlmostEqual(0.5 * self.bias * 600**2, 88, delta=0.5)
        self.assertAlmostEqual(G * EPS * 600**3 / 6, 17, delta=0.2)
        self.assertGreater(0.5 * self.bias * 3600**2, 3000)
        self.assertGreater(G * EPS * 3600**3 / 6, 3000)
        crossing = 3 * ins.NAV_ACCEL_BIAS / (G * EPS)
        self.assertAlmostEqual(crossing / 60, 53, delta=0.6)
        self.assertAlmostEqual(3 * self.bias / (G * EPS) / 60, 52, delta=0.5)
        self.assertAlmostEqual(3 * 1e-3 / (10 * HOUR), 60, delta=3)

    def test_table(self):
        good = 0.5 * self.bias * 600**2 + G * EPS * 600**3 / 6
        self.assertAlmostEqual(good / 1e3, 0.1, delta=0.01)
        for rate, km in ((1, 2), (10, 20)):
            accel = 0.5 * 1e-3 * G * 600**2
            gyro = G * rate * HOUR * 600**3 / 6
            self.assertAlmostEqual(np.hypot(accel, gyro) / 1e3 / km, 1, delta=0.25)

    def test_schuler(self):
        self.assertAlmostEqual(ins.SCHULER_PERIOD, 5063, delta=1)
        self.assertAlmostEqual(ins.SCHULER_PERIOD / 60, 84.4, delta=0.05)
        _, error = ins.stationary_error(accel_bias=ins.NAV_ACCEL_BIAS, schuler=True)
        self.assertAlmostEqual(np.abs(error).max(), 650, delta=2)
        self.assertLess(abs(error[5063]), 2)
        self.assertAlmostEqual(R * EPS, 0.31, delta=0.002)
        self.assertAlmostEqual(R * EPS * 3.6, 1.1, delta=0.02)
        self.assertAlmostEqual(R * EPS * 3.6 / 1.852, 0.6, delta=0.005)
        self.assertAlmostEqual(np.sqrt(R / (2 * G)), 570, delta=0.5)

    def test_noise(self):
        _, rms, theory = ins.random_walk_study()
        self.assertAlmostEqual(rms[-1] / theory[-1], 1, delta=0.1)

    def test_earth_rate(self):
        self.assertAlmostEqual(EARTH / HOUR, 15.04, delta=0.01)
        self.assertAlmostEqual(15.04 / 0.01, 1500, delta=5)
        north = EARTH * np.cos(np.pi / 4)
        self.assertAlmostEqual(north / HOUR, 10.6, delta=0.05)
        self.assertAlmostEqual(np.degrees(EPS / north), 0.05, delta=0.005)
        coriolis = 2 * EARTH * 250 * np.sin(np.pi / 4)
        self.assertAlmostEqual(coriolis, 0.026, delta=3e-4)
        self.assertGreater(coriolis / self.bias, 50)
        self.assertAlmostEqual(0.5 * coriolis * 600**2 / 1e3, 4.6, delta=0.05)


class FilterTest(unittest.TestCase):
    def test_one_step_by_hand(self):
        gain = 100 / 109
        self.assertAlmostEqual(gain, 0.917, delta=5e-4)
        self.assertAlmostEqual(1000 + gain * 12, 1011, delta=0.01)
        self.assertAlmostEqual(10 * np.sqrt(1 - gain), 2.9, delta=0.03)

    def test_flight(self):
        free, aided = ins.run_flight(aided=False), ins.run_flight(aided=True)
        naive = ins.run_flight(aided=True, bias_states=False)
        alone = np.linalg.norm(free["pos"] - free["truth"]["pos"], axis=1)
        fused = np.linalg.norm(aided["pos"] - aided["truth"]["pos"], axis=1)
        t = aided["t"]
        out = (t >= 360) & (t <= 420)
        fixes = (t > 30) & ~out
        self.assertAlmostEqual(alone[600], 26, delta=0.6)
        self.assertAlmostEqual(alone[-1] / 1e3, 16.5, delta=0.06)
        self.assertAlmostEqual(np.sqrt(np.mean(fused[fixes] ** 2)), 1.9, delta=0.05)
        self.assertAlmostEqual(fused[out].max(), 3.4, delta=0.06)
        bias = aided["bias"][t > 240, 2] / HOUR
        self.assertLess(np.abs(bias - 10).max(), 2.5)

        error = np.abs(naive["pos"][:, 0] - naive["truth"]["pos"][:, 0])
        band = 3 * naive["sigma"][:, 0]
        self.assertAlmostEqual(error[out].max(), 55, delta=1)
        self.assertAlmostEqual(band[out].max(), 45, delta=1)
        outside = np.mean(error[fixes] > band[fixes])
        self.assertAlmostEqual(outside, 0.11, delta=0.01)
        np.testing.assert_array_equal(naive["bias"], 0)


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        for t, error in ((60, 1.8), (600, 180), (3600, 6480)):
            self.assertAlmostEqual(0.5e-3 * t**2, error)
        self.assertAlmostEqual(2e-3 * R / G / 1e3, 1.3, delta=0.005)
        w = np.sqrt(G / R)
        early = (1 - np.cos(w * 900)) / (0.5 * (w * 900) ** 2)
        self.assertAlmostEqual(early, 1, delta=0.11)
        self.assertAlmostEqual(G / np.cos(np.radians(60)), 19.6, delta=0.05)
        self.assertAlmostEqual(EPS, 4.85e-8, delta=1e-10)
        self.assertAlmostEqual(G * EPS * 3600**3 / 6e3, 3.7, delta=0.005)
        self.assertAlmostEqual(w * 3600, 4.47, delta=0.005)
        self.assertAlmostEqual(np.sin(w * 3600), -0.97, delta=0.003)
        _, gyro = ins.schuler_error(3600.0, gyro_bias=EPS)
        self.assertAlmostEqual(gyro / 1e3, 1.35, delta=0.005)
        self.assertAlmostEqual(4 / np.sqrt(2), 2.8, delta=0.03)
        self.assertAlmostEqual(np.hypot(4, 4), 5.7, delta=0.05)


if __name__ == "__main__":
    unittest.main()
