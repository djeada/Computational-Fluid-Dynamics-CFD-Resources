"""Every number quoted in notes/applied_mechanics/mechanical_systems/gears.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


gears = load("plots/gears_involute_profile")


class GearsNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_sizes_and_contact(self):
        self.quoted((4 * 20, 80, 0), (4 * 60, 240, 0), (1500 / 3, 500, 0))
        z, ratio = gears.contact_ratio(20, 40)
        self.quoted(
            (1e3 * z, 19.31, 0.005),
            (np.pi * 4 * np.cos(np.radians(20)), 11.81, 0.005),
            (ratio, 1.64, 0.006),
            (gears.contact_ratio(20, 60)[1], 1.67, 0.005),
        )

    def test_fewest_teeth(self):
        alpha = np.radians(20)
        for ratio, teeth in ((1.0, 13), (3.0, 15), (np.inf, 18)):
            self.assertEqual(int(np.ceil(gears.min_pinion_teeth(ratio, alpha))), teeth)
        self.assertIsNotNone(gears.interference_position(8, 40))

    def test_tooth_thickness_scales_with_module(self):
        """The old half_tooth_angle used the default module for the pitch radius."""
        m, n = 2e-3, 20
        self.quoted(
            (1e3 * gears.half_tooth_angle(m * n / 2, n, m=m) * m * n / 2, 1.571, 5e-4)
        )
        big = np.array(gears.gear_outline(n, (0.0, 0.0), 0.0, m=4e-3))
        small = np.array(gears.gear_outline(n, (0.0, 0.0), 0.0, m=m))
        np.testing.assert_allclose(big, 2 * small, atol=1e-12)

    def test_tooth_force_and_stress(self):
        ft, fr, f, v = gears.tooth_forces()
        self.quoted(
            (v, 6.28, 0.005),
            (ft, 2387, 0.5),
            (f, 2541, 1),
            (fr, 869, 0.5),
            (100 * (f / ft - 1), 6, 0.5),
        )
        self.quoted(
            (gears.lewis_stress(ft, 0.04, 0.004) / 1e6, 46, 0.5),
            ((6.1 + v) / 6.1, 2.03, 0.005),
            (gears.lewis_stress(ft, 0.04, 0.004, speed=v) / 1e6, 94, 0.5),
        )
        self.quoted(((4 / 5) ** 3, 0.5, 0.02), (1500 * 60, 90000, 0))

    def test_trains(self):
        self.quoted((3 * 4 * 4, 48, 0), (0.98**3, 0.94, 0.005), (20 * 48, 1000, 50))
        carrier, _ = gears.planetary_speeds(3000.0, 0.0)
        self.quoted((carrier, 857, 0.5), (3000 / carrier, 3.5, 1e-9))
        edge = 0.048 * 100 * np.pi
        self.quoted(
            (edge, 15.1, 0.05),
            (edge / 2, 7.5, 0.05),
            (4 * (24 + 18) / 2, 84, 0),
            (edge / 2 / 0.084 * 30 / np.pi, 857, 0.5),
        )
        self.quoted(
            (1 / (gears.planetary_speeds(0.0, 1.0)[0]), 1.4, 1e-9),
            (-60 / 24, -2.5, 0),
            (84 / 3, 28, 0),
        )
        self.assertNotEqual((25 + 61) % 3, 0)

    def test_exercises(self):
        self.quoted((3 * (18 + 54) / 2, 108, 0), (54 + 6, 60, 0), (54 - 7.5, 46.5, 0))
        alpha = np.radians(20)
        rb1, rb2 = 40 * np.cos(alpha), 120 * np.cos(alpha)
        wide = np.arccos((rb1 + rb2) / 161)
        a, b = np.sqrt(44**2 - rb1**2), np.sqrt(124**2 - rb2**2)
        self.quoted(
            (rb1, 37.59, 0.005),
            (rb2, 112.76, 0.006),
            (np.degrees(wide), 20.95, 0.006),
            (a, 22.87, 0.006),
            (b, 51.58, 0.006),
        )
        path = a + b - 161 * np.sin(wide)
        self.quoted((path, 16.88, 0.01), (path / 11.81, 1.43, 0.005))
        mt = 3 / np.cos(np.radians(25))
        torque = 1e4 / (1000 * np.pi / 30)
        ft = 2 * torque / (30 * mt / 1e3)
        self.quoted(
            (mt, 3.310, 5e-4),
            (30 * mt, 99.3, 0.05),
            (torque, 95.5, 0.05),
            (ft, 1923, 1),
            (ft * np.tan(np.radians(25)), 897, 1),
        )
        self.quoted(
            (gears.planetary_speeds(3000.0, -1200.0)[0], 0, 1e-9),
            (gears.planetary_speeds(3000.0, 1200.0)[0], 1714.3, 0.05),
        )
        phi, lead = np.arctan(0.08), np.radians(4.5)
        eta = np.tan(lead) / np.tan(lead + phi)
        self.quoted(
            (np.degrees(phi), 4.57, 0.005),
            (eta, 0.493, 5e-4),
            (1500 / (1450 * np.pi / 30), 9.88, 0.005),
            (9.88 * 40 * eta, 195, 0.5),
            (1450 / 40, 36.25, 0),
        )
        self.assertLess(np.degrees(phi - lead), 0.1)


if __name__ == "__main__":
    unittest.main()
