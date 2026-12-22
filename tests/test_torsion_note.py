"""Recompute the numbers quoted in the strength of materials note torsion.md."""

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


torsion = load("plots", "materials_torsion_shear_distribution")


class RoundShaftTests(unittest.TestCase):
    def test_two_part_shaft(self):
        parts = ((500e3, 600, 0.040), (200e3, 400, 0.030))
        twist = [t * ln / (80e3 * torsion.polar_moment(d) * 1e12) for t, ln, d in parts]
        np.testing.assert_allclose(twist, [0.0149, 0.0126], atol=5e-5)
        self.assertAlmostEqual(np.degrees(sum(twist)), 1.58, delta=0.005)

    def test_solid_and_tube(self):
        solid = torsion.shaft_shear(3000, 0.030, 0.060) / 1e6
        tube = torsion.shaft_shear(3000, 0.035, 0.070, 0.050) / 1e6
        self.assertAlmostEqual(solid, 71, delta=0.5)
        self.assertAlmostEqual(tube, 60, delta=0.5)
        self.assertAlmostEqual(np.pi * 900, 2827, delta=0.5)
        self.assertAlmostEqual(np.pi * (35**2 - 25**2), 1885, delta=0.5)

    def test_motor(self):
        torque = 50e3 / (1500 * 2 * np.pi / 60)
        self.assertAlmostEqual(torque, 318.3, delta=0.05)
        d = (16 * torque * 1e3 / np.pi / 80) ** (1 / 3)
        self.assertAlmostEqual(d, 27.3, delta=0.05)


class RectangleTests(unittest.TestCase):
    def test_coefficients(self):
        table = {
            1: (0.208, 0.141),
            1.5: (0.231, 0.196),
            2: (0.246, 0.229),
            3: (0.267, 0.263),
            4: (0.282, 0.281),
            6: (0.298, 0.298),
            10: (0.312, 0.312),
        }
        for aspect, values in table.items():
            found = torsion.rectangle_coefficients(aspect)
            np.testing.assert_allclose(found, values, atol=6e-4)

    def test_aspect_below_one_is_refused(self):
        # The old function returned coefficients that hold for no rectangle.
        with self.assertRaises(ValueError):
            torsion.rectangle_coefficients(0.5)

    def test_field_agrees_with_the_coefficients(self):
        a, b = 0.050, 0.025
        alpha, beta = torsion.rectangle_coefficients(2)
        per_twist = 500 / (beta * a * b**3)
        _, short_y, short_z = torsion.rectangle_stress(a, b, a / 2, 0.0)
        _, long_y, long_z = torsion.rectangle_stress(a, b, 0.0, b / 2)
        peak = per_twist * np.hypot(long_y, long_z) / 1e6
        self.assertAlmostEqual(peak, 65, delta=0.5)
        self.assertAlmostEqual(peak, 500 / (alpha * a * b**2) / 1e6, delta=0.3)
        self.assertAlmostEqual(
            per_twist * np.hypot(short_y, short_z) / 1e6, 52, delta=0.5
        )
        self.assertAlmostEqual(np.degrees(per_twist / 80e9), 2.0, delta=0.05)

    def test_wrong_and_round_formula(self):
        polar = 50 * 25 * (50**2 + 25**2) / 12
        self.assertAlmostEqual(500e3 * np.hypot(25, 12.5) / polar, 43, delta=0.5)
        d = np.sqrt(4 * 1250 / np.pi)
        self.assertAlmostEqual(16 * 500e3 / np.pi / d**3, 40, delta=0.5)


class ThinWallTests(unittest.TestCase):
    def test_tube(self):
        area, path = 5000, 100 / 3 + 100 / 3 + 50 / 5 + 50 / 2
        flow = 1e6 / (2 * area)
        self.assertEqual(flow, 100)
        self.assertAlmostEqual(path, 101.7, delta=0.05)
        rate = 1e6 * path / (4 * area**2 * 80e3) * 1e3
        self.assertAlmostEqual(np.degrees(rate), 0.73, delta=0.005)

    def test_slit(self):
        closed, j_closed, slit, j_slit = torsion.ring_closed_and_slit(1e3, 0.050, 0.002)
        self.assertAlmostEqual(closed / 1e6, 32, delta=0.5)
        self.assertAlmostEqual(slit / 1e6, 2390, delta=5)
        self.assertAlmostEqual(slit / closed, 75)
        self.assertAlmostEqual(j_closed / j_slit, 1875)

    def test_error_of_bredt(self):
        r, t = 1.0, 0.1
        exact = (r + t / 2) / (np.pi / 2 * ((r + t / 2) ** 4 - (r - t / 2) ** 4))
        self.assertAlmostEqual(1 / (2 * np.pi * r**2 * t) / exact, 0.95, delta=0.005)


class ExerciseTests(unittest.TestCase):
    def test_exercises(self):
        self.assertAlmostEqual(1 - 0.8**4, 0.590, delta=0.0005)
        self.assertAlmostEqual((1 - 0.8**4) / 0.36, 1.64, delta=0.005)
        j = torsion.polar_moment(0.030)
        self.assertAlmostEqual(np.degrees(318.3 * 1.2 / 80e9 / j), 3.44, delta=0.005)
        need = 318.3 / 80e9 / np.radians(1)
        self.assertAlmostEqual((32 * need / np.pi) ** 0.25 * 1e3, 39.0, delta=0.05)
        stress = [torsion.shaft_shear(t, 0.025, 0.050) / 1e6 for t in (1050, 450)]
        np.testing.assert_allclose(stress, [42.8, 18.3], atol=0.05)
        turn = 1050 * 0.3 / 80e9 / torsion.polar_moment(0.050)
        self.assertAlmostEqual(turn * 1e3, 6.42, delta=0.005)
        self.assertAlmostEqual(3000 / (2 * 0.01 * 0.004) / 1e6, 37.5)
        self.assertAlmostEqual(3000 * 100 / (4 * 0.01**2 * 80e9), 0.0094, delta=5e-5)
        torque = 20e3 / (300 * np.pi / 30)
        solid = (16 * torque / np.pi / 60e6) ** (1 / 3) * 1e3
        hollow = solid / (1 - 0.75**4) ** (1 / 3)
        self.assertAlmostEqual(solid, 37.8, delta=0.05)
        self.assertAlmostEqual(solid / 10 ** (1 / 3), 17.5, delta=0.05)
        self.assertAlmostEqual(hollow, 42.9, delta=0.05)
        self.assertAlmostEqual(hollow**2 * 0.4375 / solid**2, 0.56, delta=0.005)


if __name__ == "__main__":
    unittest.main()
