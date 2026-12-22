"""Menisci, drop shapes and every number quoted in the surface-tension note."""

import importlib.util
import unittest
from math import cos, pi, radians, sin, sqrt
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


tube = load("meniscus_behavior")
drop = load("pressure_difference_across_spherical_droplet")
WATER = tube.LIQUIDS["water"]
MERCURY = tube.LIQUIDS["mercury"]


class MeniscusTests(unittest.TestCase):
    def test_vertical_force_balance_is_exact(self):
        # The pull along the wall carries the weight of all liquid above level zero.
        for sigma, rho, theta in (WATER, MERCURY, (0.03, 800.0, 60.0)):
            for radius in (3e-4, 2e-3, 8e-3):
                r, z = tube.meniscus(radius, sigma, rho, theta, points=4000)
                volume = np.sum(pi * (z[1:] + z[:-1]) * (r[1:] ** 2 - r[:-1] ** 2) / 2)
                pull = 2 * pi * radius * sigma * cos(radians(theta))
                self.assertAlmostEqual(rho * tube.G * volume / pull, 1, delta=2e-3)
                self.assertAlmostEqual(r[-1] / radius, 1, places=6)

    def test_surface_meets_the_wall_at_the_contact_angle(self):
        r, z = tube.meniscus(2e-3, 0.0728, 998.0, 30.0, points=20000)
        slope = np.degrees(np.arctan2(z[-1] - z[-2], r[-1] - r[-2]))
        self.assertAlmostEqual(90 - slope, 30, delta=0.05)

    def test_neutral_contact_angle_leaves_the_surface_flat(self):
        self.assertEqual(abs(tube.meniscus(1e-3, 0.05, 900.0, 90.0)[1]).max(), 0)


class DropTests(unittest.TestCase):
    def test_volume_contact_angle_and_height(self):
        for microlitres in (1, 100, 1000):
            r, z = drop.sessile_drop(microlitres * 1e-9)
            volume = -np.sum(pi * (r[1:] ** 2 + r[:-1] ** 2) / 2 * np.diff(z))
            self.assertAlmostEqual(volume * 1e9 / microlitres, 1, delta=0.03)
            self.assertAlmostEqual(z[-1], 0)

    def test_small_drop_is_a_spherical_cap(self):
        volume, c = 1e-12, cos(radians(100))
        radius = (3 * volume / (pi * (2 + c) * (1 - c) ** 2)) ** (1 / 3)
        _, z = drop.sessile_drop(volume)
        self.assertAlmostEqual(z[0] / (radius * (1 - c)), 1, delta=2e-3)

    def test_quoted_sizes(self):
        for microlitres, height, width in ((1, 0.84, 1.5), (1000, 4.4, 19.8)):
            r, z = drop.sessile_drop(microlitres * 1e-9)
            self.assertAlmostEqual(1e3 * z[0], height, delta=0.03)
            self.assertAlmostEqual(2e3 * r.max(), width, delta=0.06)
        length = tube.capillary_length(0.0728, 998.0)
        self.assertAlmostEqual(2e3 * length * sin(radians(50)), 4.2, places=1)


class NoteNumberTests(unittest.TestCase):
    def test_pressure_jumps(self):
        jump = drop.laplace_pressure_jump
        self.assertAlmostEqual(jump(0.0728, 1e-3), 146, delta=0.5)
        self.assertAlmostEqual(jump(0.0728, 1e-3) / (998 * 9.81) * 1e3, 15, delta=0.2)
        self.assertAlmostEqual(2 * 0.0728 / 101325 * 1e6, 1.4, places=1)
        self.assertAlmostEqual(jump(0.0728, 1e-6) / 1e5, 1.46, places=2)
        self.assertAlmostEqual(jump(0.0728, 1e-6) / 101325, 1.44, places=2)
        self.assertAlmostEqual(2 * jump(0.025, 0.02), 5)

    def test_capillary_rise(self):
        for radius, liquid, simple, exact in (
            (2e-3, WATER, 7.4, 6.8),
            (2e-3, MERCURY, -2.8, -2.4),
        ):
            self.assertAlmostEqual(
                1e3 * tube.jurin_height(radius, *liquid), simple, places=1
            )
            self.assertAlmostEqual(
                1e3 * tube.meniscus(radius, *liquid)[1][0], exact, places=1
            )
        self.assertAlmostEqual(7.436 - 2 / 3, 6.8, places=1)
        errors = {
            r: tube.jurin_height(r, *WATER) / tube.meniscus(r, *WATER)[1][0] - 1
            for r in (1e-3, 5e-3)
        }
        self.assertAlmostEqual(errors[1e-3], 0.02, delta=5e-3)
        self.assertGreater(errors[5e-3], 0.5)
        self.assertAlmostEqual(1e3 * tube.jurin_height(1e-3, *MERCURY), -5.6, places=1)
        self.assertLess(-1e3 * tube.meniscus(0.01, *MERCURY)[1][0], 0.1)
        self.assertAlmostEqual(tube.jurin_height(20e-6, *WATER), 0.74, places=2)
        self.assertAlmostEqual(tube.jurin_height(0.496e-6, *WATER), 30, delta=0.1)

    def test_scales(self):
        self.assertAlmostEqual(1e3 * tube.capillary_length(*WATER[:2]), 2.7, places=1)
        self.assertAlmostEqual(1e3 * tube.capillary_length(*MERCURY[:2]), 1.9, places=1)
        far = tube.capillary_length(*WATER[:2], g=9.81e-6)
        self.assertAlmostEqual(far, 2.7, places=1)
        for size, bond in ((1e-3, 0.13), (1e-2, 13)):
            self.assertAlmostEqual(998 * 9.81 * size**2 / 0.0728 / bond, 1, delta=0.04)
        largest = sqrt(12 * 3 * 0.6 * 0.0728 / (4 * 998 * 9.81))
        self.assertAlmostEqual(1e3 * largest, 6.3, places=1)
        self.assertAlmostEqual(1e-3 * 1e-3 / 0.0728 * 1e5, 1.4, places=1)


if __name__ == "__main__":
    unittest.main()
