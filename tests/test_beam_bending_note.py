"""Recompute the numbers quoted in the strength of materials note beam_bending.md."""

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


beams = load("algorithms", "beams_shear_moment_diagrams")


class SectionTests(unittest.TestCase):
    def test_ruler(self):
        self.assertEqual((2 * 30**3) / (30 * 2**3), 225)

    def test_t_section(self):
        centre, inertia, depth = beams.section_properties(beams.T_SECTION)
        self.assertAlmostEqual(centre, 139.1, delta=0.05)
        self.assertAlmostEqual(inertia / 1e6, 40.3, delta=0.05)
        self.assertAlmostEqual(-10e6 * (depth - centre) / inertia, -15.1, delta=0.05)
        self.assertAlmostEqual(10e6 * centre / inertia, 34.5, delta=0.05)

    def test_shear_stress(self):
        centre = beams.section_properties(beams.T_SECTION)[0]
        peak = float(beams.section_shear(beams.T_SECTION, 50e3, centre))
        self.assertAlmostEqual(peak, 12.0, delta=0.05)
        rectangle = float(beams.section_shear([(100, 200)], 10e3, 100.0))
        self.assertAlmostEqual(rectangle, 1.5 * 10e3 / 20e3)
        # The stresses must add up to the shear force.
        y = np.linspace(0, 200, 20001)
        width = np.where(y < 170, 30, 200)
        tau = np.array([beams.section_shear(beams.T_SECTION, 50e3, v) for v in y[::10]])
        self.assertAlmostEqual(
            np.trapezoid(tau * width[::10], y[::10]) / 50e3, 1, delta=0.005
        )

    def test_reinforced_timber(self):
        y = (20000 * 110 + 20000 * 5) / 40000
        self.assertEqual(y, 57.5)
        i = 100 * 200**3 / 12 + 2000 * 10**3 / 12 + 2 * 20000 * 52.5**2
        self.assertAlmostEqual(i / 1e6, 177.1, delta=0.05)
        self.assertAlmostEqual(10e6 * 152.5 / i, 8.6, delta=0.05)
        self.assertAlmostEqual(10e6 * 47.5 / i, 2.7, delta=0.05)
        self.assertAlmostEqual(20 * 10e6 * 57.5 / i, 64.9, delta=0.05)
        self.assertAlmostEqual(10e6 * 6 / 100 / 200**2, 15)


class DeflectionTests(unittest.TestCase):
    def test_cantilever_with_two_loads(self):
        ei = 200e3 * 5e6
        uniform, tip = 8 * 2000**4 / 8 / ei, 2000 * 2000**3 / 3 / ei
        self.assertAlmostEqual(uniform, 16.0)
        self.assertAlmostEqual(tip, 5.3, delta=0.05)
        self.assertAlmostEqual(uniform + tip, 21.3, delta=0.05)

    def test_three_kinds_of_support(self):
        for ends, sag, wall in (
            (("pin", "roller"), 10.5, 0),
            (("fixed", "roller"), 4.4, -45),
            (("fixed", "fixed"), 2.1, -30),
        ):
            beam = beams.uniform_beam(*ends)
            nodes, v, _, reactions = beams.solve_beam(beam)
            self.assertAlmostEqual(-v.min() * 1e3, sag, delta=0.05)
            moment = beams.internal_forces(beam, reactions, np.array([0.0]))[1]
            self.assertAlmostEqual(moment[0] / 1e3, wall, delta=0.01)

    def test_propped_cantilever(self):
        self.assertAlmostEqual(3 / 8 * 60, 22.5)
        self.assertAlmostEqual(9 / 128 * 360, 25.3, delta=0.05)
        x = np.linspace(0, 1, 100001)
        shape = x**2 / 16 - 5 * x**3 / 48 + x**4 / 24
        self.assertAlmostEqual(1 / shape.max(), 185, delta=0.5)

    def test_shear_deflection(self):
        ratio = beams.shear_deflection_ratio
        self.assertAlmostEqual(ratio(10, 2.6), 0.008, delta=0.0005)
        self.assertAlmostEqual(ratio(3, 2.6), 0.087, delta=0.0005)
        for slender, e_over_g in ((3.95, 2.6), (9.8, 16), (12.7, 27)):
            self.assertAlmostEqual(ratio(slender, e_over_g), 0.05, delta=0.0005)


class ExerciseTests(unittest.TestCase):
    def test_exercises(self):
        self.assertAlmostEqual(20e6 * 6 / 100 / 200**2, 30)
        self.assertAlmostEqual(20e6 * 6 / 200 / 100**2, 60)
        self.assertAlmostEqual(12 * 25 / 8, 37.5)
        self.assertAlmostEqual(37.5e6 * 150 / 8e7, 70.3, delta=0.05)
        self.assertAlmostEqual(5 * 12 * 5000**4 / 384 / 200e3 / 8e7, 6.10, delta=0.005)
        self.assertAlmostEqual(5000 / 360, 13.9, delta=0.05)
        self.assertAlmostEqual(1.5 * 10e3 / 20e3, 0.75)
        self.assertAlmostEqual(5 / 384 - 1 / 96, 1 / 384)


if __name__ == "__main__":
    unittest.main()
