"""Recompute the numbers quoted in the strength of materials note buckling.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(category, name):
    path = SCRIPTS / category / name / "main.py"
    spec = importlib.util.spec_from_file_location(f"{name}_for_note", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


buckling = load("plots", "beams_buckling_curves")


AREA, INERTIA, LENGTH = 5890.0, 15.4e6, 5000.0  # W200x46 in mm


class EulerTests(unittest.TestCase):
    def test_ruler(self):
        load = np.pi**2 * 3000 * 20 / 300**2
        self.assertAlmostEqual(load, 6.6, delta=0.05)
        self.assertAlmostEqual(load / 60, 0.11, delta=0.005)

    def test_effective_lengths(self):
        quoted = {
            "Pinned-pinned": (1, 1),
            "Fixed-free": (2, 0.25),
            "Fixed-pinned": (0.699, 2.05),
            "Fixed-fixed": (0.5, 4),
        }
        for condition, (factor, load) in quoted.items():
            found = buckling.effective_length_factor(condition)
            self.assertAlmostEqual(found, factor, delta=0.0005)
            self.assertAlmostEqual(1 / found**2, load, delta=0.005)

    def test_curves_at_the_corner(self):
        corner = np.pi * np.sqrt(200e3 / 250)
        self.assertAlmostEqual(corner, 89, delta=0.5)
        self.assertAlmostEqual(buckling.transition_slenderness(), 126, delta=0.5)
        self.assertAlmostEqual(
            float(buckling.johnson_stress(corner)) / 1e6, 187.5, delta=0.01
        )
        self.assertAlmostEqual(
            float(buckling.aisc_stress(corner)) / 1e6, 164.5, delta=0.01
        )


class ColumnTests(unittest.TestCase):
    def test_steel_column(self):
        radius = np.sqrt(INERTIA / AREA)
        slender = LENGTH / radius
        self.assertAlmostEqual(radius, 51.1, delta=0.05)
        self.assertAlmostEqual(slender, 97.8, delta=0.05)
        for curve, stress, load in (
            (buckling.euler_stress, 206, 1216),
            (buckling.johnson_stress, 174, 1027),
            (buckling.aisc_stress, 151, 887),
        ):
            value = float(curve(slender)) / 1e6
            self.assertAlmostEqual(value, stress, delta=0.5)
            self.assertAlmostEqual(value * AREA / 1e3, load, delta=0.6)
        self.assertAlmostEqual(1216 / 887, 1.37, delta=0.005)
        self.assertAlmostEqual(250 * AREA / 1e3, 1470, delta=5)
        fixed = float(buckling.johnson_stress(slender / 2)) / 1e6
        self.assertAlmostEqual(slender / 2, 48.9, delta=0.05)
        self.assertAlmostEqual(fixed, 231, delta=0.5)
        self.assertAlmostEqual(fixed * AREA / 1e3, 1361, delta=0.6)
        self.assertAlmostEqual(4 * 1216, 4864)

    def test_eurocode_reduction(self):
        lam = LENGTH / np.sqrt(INERTIA / AREA) / (np.pi * np.sqrt(800))
        phi = 0.5 * (1 + 0.49 * (lam - 0.2) + lam**2)
        chi = 1 / (phi + np.sqrt(phi**2 - lam**2))
        self.assertAlmostEqual(chi, 0.48, delta=0.005)
        self.assertAlmostEqual(chi * 250 * AREA / 1e3, 713, delta=0.6)

    def test_strut(self):
        for d, load in ((90, 706), (100, 1077)):
            slender = 3000 / (d / 4)
            self.assertGreater(slender, buckling.transition_slenderness(sy=350e6))
            stress = float(buckling.euler_stress(slender)) / 1e6
            self.assertAlmostEqual(stress * np.pi * d**2 / 4 / 1e3, load, delta=0.6)

    def test_secant_example(self):
        radius = 51.1
        mean = 400e3 / AREA
        angle = LENGTH / 2 / radius * np.sqrt(mean / 200e3)
        self.assertAlmostEqual(mean, 67.9, delta=0.05)
        self.assertAlmostEqual(10 * 100 / radius**2, 0.383, delta=0.001)
        self.assertAlmostEqual(angle, 0.902, delta=0.001)
        self.assertAlmostEqual(1 / np.cos(angle), 1.612, delta=0.002)
        stress = mean * (1 + 1000 / radius**2 / np.cos(angle))
        self.assertAlmostEqual(stress, 109.8, delta=0.1)
        self.assertAlmostEqual(stress / mean - 1, 0.62, delta=0.005)

    def test_secant_curve_without_eccentricity(self):
        # The bracketing of the root failed for a centred load.
        found = buckling.secant_stress(np.array([40.0, 150.0]), 0.0)
        euler = float(buckling.euler_stress(150.0))
        np.testing.assert_allclose(found, [250e6, euler])
        close = buckling.secant_stress(np.array([40.0, 150.0]), 1e-6)
        np.testing.assert_allclose(close, found, rtol=1e-3)


class ImperfectionTests(unittest.TestCase):
    def test_amplification(self):
        np.testing.assert_allclose(buckling.amplification([0.5, 0.8]), [2, 5])

    def test_southwell(self):
        exact, loads, delta = buckling.southwell_readings()
        fit, bow = buckling.southwell_fit(loads, delta)
        self.assertAlmostEqual(exact / 1e3, 19.62, delta=0.005)
        self.assertAlmostEqual(fit / 1e3, 19.63, delta=0.005)
        self.assertAlmostEqual(bow * 1e3, 2.0, delta=0.005)

    def test_first_yield_satisfies_its_equation(self):
        area, modulus = np.pi * 0.03**2 / 4, np.pi * 0.03**3 / 32
        load = buckling.first_yield_load(19.6e3, area, modulus, 0.002)
        bow = 0.002 * float(buckling.amplification(load / 19.6e3))
        self.assertAlmostEqual((load / area + load * bow / modulus) / 250e6, 1)
        self.assertLess(load, 19.6e3)

    def test_rayleigh(self):
        x = np.linspace(0, 1, 20001)
        curvature, slope = 6 - 6 * x, 6 * x - 3 * x**2
        value = np.trapezoid(curvature**2, x) / np.trapezoid(slope**2, x)
        self.assertAlmostEqual(value, 2.50, delta=0.005)
        self.assertAlmostEqual(value / (np.pi**2 / 4), 1.013, delta=0.0005)


class ExerciseTests(unittest.TestCase):
    def test_exercises(self):
        self.assertEqual(100**2 / 50**2, 4)
        inertia, area = np.pi * (50**4 - 44**4) / 64, np.pi * (50**2 - 44**2) / 4
        load = np.pi**2 * 70e3 * inertia / 4000**2
        self.assertAlmostEqual(load / 1e3, 5.30, delta=0.005)
        self.assertAlmostEqual(load / area, 12.0, delta=0.05)
        self.assertAlmostEqual(load / 1e3 / 1.05**2, 4.81, delta=0.005)
        self.assertAlmostEqual(np.sqrt(2 * np.pi**2 * 70e3 / 240), 75.9, delta=0.05)
        johnson = float(buckling.johnson_stress(80, sy=350e6)) / 1e6
        euler = float(buckling.euler_stress(80)) / 1e6
        self.assertAlmostEqual(johnson, 250.7, delta=0.05)
        self.assertAlmostEqual(johnson * np.pi * 900 / 1e3, 709, delta=0.5)
        self.assertAlmostEqual(euler / johnson, 1.23, delta=0.005)
        reduced = 4 * 200 * 50 / (np.sqrt(200) + np.sqrt(50)) ** 2
        self.assertAlmostEqual(reduced, 88.9, delta=0.05)
        self.assertAlmostEqual(np.pi**2 * 50e3 / 80**2, 77.1, delta=0.05)
        self.assertAlmostEqual(np.pi**2 * 88.9e3 / 80**2, 137.1, delta=0.05)
        self.assertAlmostEqual(3 / (np.pi**2 / 4), 1.22, delta=0.005)


if __name__ == "__main__":
    unittest.main()
