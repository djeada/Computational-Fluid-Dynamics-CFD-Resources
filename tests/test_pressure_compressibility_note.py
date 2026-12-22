"""Every number quoted in the note on pressure and compressibility."""

import importlib.util
import unittest
from math import sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1] / "scripts/plots"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / name / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


depth = load("pressure_variation_with_depth")
gas = load("probability_distribution_function_of_nitrogen_molecules")
ATM = 101325.0


class MolecularPressureTests(unittest.TestCase):
    def test_distribution_moments(self):
        v, step = np.linspace(0, 6000, 60001, retstep=True)
        density = gas.maxwell_boltzmann_distribution(v, 300)
        _, mean, rms = gas.characteristic_speeds(300)
        self.assertAlmostEqual(density.sum() * step, 1, places=8)
        self.assertAlmostEqual((v * density).sum() * step, mean, places=4)
        self.assertAlmostEqual(sqrt((v**2 * density).sum() * step), rms, places=4)

    def test_impacts_give_one_atmosphere(self):
        n = ATM / (gas.K_B * 300)
        rms = gas.characteristic_speeds(300)[2]
        self.assertAlmostEqual(n / 1e25, 2.45, places=2)
        self.assertAlmostEqual(rms, 517, delta=0.5)
        self.assertAlmostEqual(n * gas.M_N2 * rms**2 / 3, ATM, places=6)
        self.assertAlmostEqual(2.45e25 * 4.65e-26 * 517**2 / 3 / 1e5, 1.0, places=1)


class NoteNumberTests(unittest.TestCase):
    def test_stiffness_and_sound(self):
        bulk = depth.BULK_MODULUS_WATER
        self.assertAlmostEqual(100 * ATM / bulk, 0.005, places=3)
        self.assertAlmostEqual(bulk / ATM, 2e4, delta=2e3)
        self.assertAlmostEqual(sqrt(bulk / 1000), 1483, delta=0.5)
        self.assertAlmostEqual(sqrt(1.4 * 287 * 293.15), 343, delta=0.5)
        hammer = 1000 * 1483 * 2
        self.assertAlmostEqual(hammer / 1e6, 2.97, places=2)
        self.assertAlmostEqual(hammer / ATM, 29, delta=0.5)

    def test_mach_table(self):
        rows = [
            (0.1, 34, 0.5, 0.5, 0.7),
            (0.3, 103, 4.5, 4.6, 6.4),
            (0.5, 172, 12.5, 13.0, 18.6),
            (1.0, 343, 50, 57.7, 89.3),
        ]
        for mach, speed, estimate, density, pressure in rows:
            ratio = depth.stagnation_density_ratio(mach)
            self.assertAlmostEqual(mach * 343.2, speed, delta=0.5)
            self.assertAlmostEqual(50 * mach**2, estimate, places=6)
            self.assertAlmostEqual(100 * (ratio - 1), density, delta=0.051)
            self.assertAlmostEqual(100 * (ratio**1.4 - 1), pressure, delta=0.051)

    def test_density_with_height(self):
        self.assertAlmostEqual(1000 * 9.81 * 11000 / 2.2e9, 0.05, delta=2e-3)
        high = depth.standard_pressure(1000) / (287 * (288.15 - 6.5))
        self.assertAlmostEqual(1 - high / 1.225, 0.1, delta=0.01)

    def test_time_steps_and_exercises(self):
        self.assertAlmostEqual(1 + 343, 344)
        sound = sqrt(1.4 * 287 * 288.15)
        self.assertAlmostEqual(sound, 340.3, places=1)
        self.assertAlmostEqual(100 / sound, 0.294, places=3)
        self.assertAlmostEqual(0.294**2 / 2, 0.043, places=3)
        self.assertAlmostEqual(0.01 * 2.2e9 / 9810, 2240, delta=5)
        self.assertAlmostEqual(0.01 * ATM / 9810, 0.10, places=2)
        self.assertAlmostEqual(1e-3 / 341 * 1e6, 2.93, places=2)

    def test_projection_exercise(self):
        # Spectral projection of u* = U0 + e sin x leaves the uniform flow.
        x = np.linspace(0, 2 * np.pi, 64, endpoint=False)
        rho, dt, eps = 1.2, 0.01, 0.3
        k = np.fft.fftfreq(64, 1 / 64)
        star = 2.0 + eps * np.sin(x)
        source = rho / dt * np.fft.ifft(1j * k * np.fft.fft(star)).real
        safe = np.where(k == 0, 1, k)
        p_hat = np.where(k == 0, 0, -np.fft.fft(source) / safe**2)
        np.testing.assert_allclose(
            np.fft.ifft(p_hat).real, -rho * eps / dt * np.cos(x), atol=1e-9
        )
        new = star - dt / rho * np.fft.ifft(1j * k * p_hat).real
        np.testing.assert_allclose(new, 2.0, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
