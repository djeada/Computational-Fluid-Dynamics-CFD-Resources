"""Hydrostatic loads, floating stability and the numbers in the hydrostatics note."""

import importlib.util
import io
import unittest
from contextlib import redirect_stderr
from math import atan, cos, degrees, radians, sin, sqrt, tan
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
barge = load("archimedes_principle")
G, ATM = 9.81, 101325.0


class ScriptTests(unittest.TestCase):
    def test_atmosphere_satisfies_the_pressure_balance(self):
        z = np.array([0.0, 2e3, 9e3])
        for law, temperature in (
            (depth.isothermal_pressure, 288.15 + 0 * z),
            (depth.standard_pressure, 288.15 - 6.5e-3 * z),
        ):
            slope = (law(z + 1) - law(z - 1)) / 2
            np.testing.assert_allclose(slope, -G * law(z) / 287 / temperature, 1e-6)
        # Tabulated standard atmosphere at 5 km: 54.02 kPa.
        self.assertAlmostEqual(depth.standard_pressure(5000) / 1e3, 54.0, delta=0.1)

    def test_gate_load_matches_a_sum_over_strips(self):
        h = np.linspace(1, 3, 20001)
        h = (h[1:] + h[:-1]) / 2
        load_per_strip = 1000 * G * h * 2 * 1e-4
        force, centre = depth.gate_load(1, 3, 2)
        self.assertAlmostEqual(force / load_per_strip.sum(), 1, places=8)
        self.assertAlmostEqual(
            centre, (h * load_per_strip).sum() / load_per_strip.sum(), places=7
        )

    def test_righting_arm_matches_the_wall_sided_formula(self):
        # Exact for a box until the deck edge or the bilge crosses the surface.
        gm, bm = barge.metacentric_height(), 2.0
        for angle in (0.05, 0.2, 0.4):
            exact = sin(angle) * (gm + bm * tan(angle) ** 2 / 2)
            self.assertAlmostEqual(barge.heeled_barge(angle)["GZ"], exact, places=9)

    def test_heeling_keeps_the_displaced_area(self):
        for angle in (0.0, 0.3, 1.0):
            hull = barge.heeled_barge(angle)["hull"]
            area, _ = barge.area_and_centroid(barge.clip_below(hull, 0.0))
            self.assertAlmostEqual(area, 9.0, places=9)

    def test_floating_and_sinking_blocks(self):
        weight, buoyancy, floats, fraction = barge.buoyancy_state(500, 1000, 1)
        self.assertTrue(floats)
        self.assertEqual((weight, fraction), (buoyancy, 0.5))
        weight, buoyancy, floats, _ = barge.buoyancy_state(2700, 1000, 1)
        self.assertFalse(floats)
        self.assertAlmostEqual(weight - buoyancy, 1700 * G)

    def test_impossible_densities_are_rejected(self):
        # A zero density used to crash the drawing with a division by zero.
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            barge.parse_args(["--object-density", "0"])


class NoteNumberTests(unittest.TestCase):
    def test_pool_barometer_and_lift(self):
        pressure = depth.hydrostatic_pressure
        self.assertAlmostEqual(pressure(3, 1000, G, 0) / 1e3, 29.4, places=1)
        self.assertAlmostEqual(0.65e-4 * 29430, 2, delta=0.2)
        self.assertAlmostEqual(ATM / (13595 * G), 0.760, places=3)
        self.assertAlmostEqual(ATM / (1000 * G), 10.3, places=1)
        self.assertAlmostEqual(200 / 5e-4, 400e3)
        self.assertAlmostEqual(200 / 5e-4 * 250e-4, 10e3)

    def test_atmosphere(self):
        self.assertAlmostEqual(287 * 288.15 / G / 1e3, 8.4, places=1)
        self.assertAlmostEqual(G / (287 * 6.5e-3), 5.26, places=2)
        self.assertAlmostEqual(depth.standard_pressure(8849) / 1e3, 31, delta=0.5)
        self.assertAlmostEqual(depth.isothermal_pressure(8849) / 1e3, 35, delta=0.5)
        simple = ATM - ATM / (287 * 288.15) * G * 1200
        error = 1 - simple / depth.standard_pressure(1200)
        self.assertAlmostEqual(error, 0.01, delta=1e-3)

    def test_gate(self):
        force, centre = depth.gate_load(1, 3, 2)
        self.assertAlmostEqual(force / 1e3, 78.5, places=1)
        self.assertAlmostEqual(centre, 2.17, places=2)
        self.assertAlmostEqual(2 + (4 / 3) / 8, centre, places=9)
        self.assertAlmostEqual(force * 0.1667 / 1e3, 13.1, places=1)
        self.assertAlmostEqual(force / G / 1e3, 8, places=1)

    def test_barge(self):
        self.assertAlmostEqual(barge.metacentric_height(), 0.75)
        self.assertAlmostEqual(barge.metacentric_height(kg=2.9), -0.15)

        def arm(angle, kg=2.0):
            return barge.heeled_barge(radians(angle), kg=kg)["GZ"]

        self.assertAlmostEqual(arm(15), 0.21, places=2)
        self.assertAlmostEqual(degrees(atan(1.5 / 3)), 27, delta=0.5)
        self.assertGreater(arm(67.5), 0)
        self.assertLess(arm(68.5), 0)
        self.assertLess(arm(20.5, 2.9) * arm(21.5, 2.9), 0)
        self.assertLess(arm(35.5, 2.9) * arm(36.5, 2.9), 0)

    def test_limits_and_exercises(self):
        self.assertAlmostEqual(degrees(atan(3 / G)), 17, delta=0.1)
        trench = 1025 * G * 11000
        self.assertAlmostEqual(trench / 1e8, 1.106, places=3)
        self.assertAlmostEqual(trench / ATM, 1090, delta=5)
        force, centre = depth.gate_load(0, 18, 1)
        self.assertAlmostEqual(force / 1e6, 1.59, places=2)
        self.assertAlmostEqual(centre, 12)
        self.assertAlmostEqual(force * 6 / 1e6, 9.5, places=1)
        self.assertAlmostEqual(917 / 1025, 0.895, places=3)
        self.assertAlmostEqual(sqrt(22.5), 4.74, places=2)
        self.assertAlmostEqual(barge.metacentric_height(beam=sqrt(22.5)), 0)
        self.assertAlmostEqual((1.204 - 0.166) * 5, 5.19, places=2)
        self.assertAlmostEqual(cos(0) * 1.204 * 5, 6.02, places=2)


if __name__ == "__main__":
    unittest.main()
