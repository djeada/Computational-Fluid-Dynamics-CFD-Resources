"""Recompute the numbers quoted in the strength of materials note combined_loading.md."""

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


envelopes = load("plots", "beams_failure_envelopes")


class ShaftTests(unittest.TestCase):
    def test_stresses_and_factors(self):
        bending, shear = envelopes.shaft_stresses(1.2e6, 0.8e6, 50)
        self.assertAlmostEqual(bending, 97.8, delta=0.05)
        self.assertAlmostEqual(shear, 32.6, delta=0.05)
        s1, s2 = envelopes.principal_plane(bending, 0, shear)
        np.testing.assert_allclose([s1, s2], [107.7, -9.9], atol=0.05)
        self.assertAlmostEqual((s1 - s2) / 2, 58.8, delta=0.05)
        self.assertAlmostEqual(envelopes.von_mises(s1, s2), 113, delta=0.5)
        self.assertAlmostEqual(
            250e6 / envelopes.von_mises(s1, s2) / 1e6, 2.21, delta=0.005
        )
        self.assertAlmostEqual(250 / (s1 - s2), 2.13, delta=0.005)
        self.assertAlmostEqual(np.sqrt(3) * shear, 56, delta=0.5)
        direct = 16 / np.pi / 50**3 * np.sqrt(4 * 1.2e6**2 + 3 * 0.8e6**2)
        self.assertAlmostEqual(direct, envelopes.von_mises(s1, s2))


class ColumnTests(unittest.TestCase):
    def test_two_positions(self):
        self.assertAlmostEqual(500e3 / 9e4, 5.56, delta=0.005)
        for y, value in ((150, -10.0), (-150, -1.11)):
            stress = envelopes.eccentric_stress(y, 0, 500e3, 40, 0)
            self.assertAlmostEqual(stress, value, delta=0.005)
        corner = envelopes.eccentric_stress(-150, -150, 500e3, 30, 25)
        self.assertAlmostEqual(corner, 0.56, delta=0.005)

    def test_kern_agrees_with_the_stress(self):
        rng = np.random.default_rng(1)
        for e_y, e_z in rng.uniform(-60, 60, (200, 2)):
            corners = [
                envelopes.eccentric_stress(y, z, 1, e_y, e_z)
                for y in (-150, 150)
                for z in (-150, 150)
            ]
            self.assertEqual(max(corners) <= 0, envelopes.inside_kern(e_y, e_z))

    def test_kern_of_a_circle(self):
        # e c / r^2 = 1 with c = d/2 and r = d/4 gives e = d/8.
        self.assertAlmostEqual((1 / 4) ** 2 / (1 / 2), 1 / 8)


class TankTests(unittest.TestCase):
    def test_all_loads_act_together(self):
        hoop, axial = 2 * 400 / 8, 2 * 400 / 16 + 300e3 / (2 * np.pi * 400 * 8)
        shear = 200e6 / (2 * np.pi * 400**2 * 8)
        self.assertEqual(hoop, 100)
        self.assertAlmostEqual(axial, 64.9, delta=0.05)
        self.assertAlmostEqual(shear, 24.9, delta=0.05)
        # The old note left the axial force out and gave 110.3 and 39.7 MPa.
        found = envelopes.principal_plane(hoop, axial, shear)
        np.testing.assert_allclose(found, [112.9, 52.0], atol=0.05)
        self.assertAlmostEqual(250 / (hoop - axial), 7.1, delta=0.05)

    def test_thick_wall(self):
        ratio = (1.1**2 + 1) / (1.1**2 - 1)
        self.assertAlmostEqual(ratio / 10, 1.05, delta=0.005)


class CriteriaTests(unittest.TestCase):
    def test_factors_in_the_figure(self):
        quoted = {"A": (2.13, 2.21), "B": (2.50, 2.84), "C": (1.04, 1.20)}
        for label, s1, s2 in envelopes.DUCTILE_POINTS:
            found = envelopes.safety_tresca(s1, s2), envelopes.safety_von_mises(s1, s2)
            np.testing.assert_allclose(found, quoted[label[0]], atol=0.006)
        quoted = {"D": (2.14, 2.14), "E": (1.78, 1.39), "F": (1.88, 1.31)}
        for label, s1, s2 in envelopes.BRITTLE_POINTS:
            found = (
                envelopes.safety_max_normal(s1, s2),
                envelopes.safety_coulomb_mohr(s1, s2),
            )
            np.testing.assert_allclose(found, quoted[label[0]], atol=0.006)


class ExerciseTests(unittest.TestCase):
    def test_exercises(self):
        stress = [envelopes.eccentric_stress(y, 0, 500e3, 60, 0) for y in (-150, 150)]
        np.testing.assert_allclose(stress, [1.11, -12.2], atol=0.05)
        s1, s2 = envelopes.principal_plane(80, -40, 30)
        np.testing.assert_allclose([s1, s2], [87.1, -47.1], atol=0.05)
        self.assertAlmostEqual(envelopes.von_mises(s1, s2), 117.9, delta=0.05)
        self.assertAlmostEqual(np.degrees(np.arctan(0.5)) / 2, 13.3, delta=0.05)
        d = (16 * np.sqrt(4 * 1200**2 + 3 * 800**2) / np.pi / 175e6) ** (1 / 3)
        self.assertAlmostEqual(d * 1e3, 43.2, delta=0.05)
        d = (16 * np.hypot(1200, 800) / np.pi / 87.5e6) ** (1 / 3)
        self.assertAlmostEqual(d * 1e3, 43.8, delta=0.05)
        tau = 1 / (1 / 214 + 1 / 752)
        self.assertAlmostEqual(tau, 166.6, delta=0.05)
        modulus = np.pi * 40**3 / 16
        self.assertAlmostEqual(214 * modulus / 1e6, 2.69, delta=0.005)
        self.assertAlmostEqual(tau * modulus / 1e6, 2.09, delta=0.005)


if __name__ == "__main__":
    unittest.main()
