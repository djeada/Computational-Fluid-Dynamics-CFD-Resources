"""Recompute the numbers quoted in the strength of materials note shear_moment.md."""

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


def diagrams(beam, x):
    reactions = beams.solve_beam(beam)[-1]
    return beams.internal_forces(beam, reactions, np.asarray(x, dtype=float))


class PlankTests(unittest.TestCase):
    def test_cut(self):
        shear, moment = diagrams(beams.plank(), [0.5, 1.0, 2.0])
        self.assertAlmostEqual(shear[0], 533, delta=0.5)
        self.assertAlmostEqual(shear[2], -267, delta=0.5)
        self.assertAlmostEqual(moment[1], 533, delta=0.5)
        self.assertAlmostEqual(moment[2], 267, delta=0.5)


class OverhangingBeamTests(unittest.TestCase):
    def test_walk_along_the_beam(self):
        x = [1.6, 3.0, 4.4999999, 4.5, 5.9999999, 8.0]
        shear, moment = diagrams(beams.overhanging_beam(), x)
        quoted = [12.8, 3, -18, -9, -30, 0]
        np.testing.assert_allclose(moment / 1e3, quoted, atol=0.002)
        self.assertAlmostEqual(shear[1] / 1e3, -14, delta=0.001)

    def test_zero_of_the_moment_and_tip(self):
        # Between 3 and 4.5 m: 3 - 14 (x - 3) = 0.
        self.assertAlmostEqual(3 + 3 / 14, 3.21, delta=0.005)
        self.assertAlmostEqual(
            diagrams(beams.overhanging_beam(), [3 + 3 / 14])[1][0], 0, delta=1
        )
        tip = beams.solve_beam(beams.overhanging_beam())[1][-1]
        self.assertAlmostEqual(tip * 1e3, -5.85, delta=0.005)

    def test_macaulay_line(self):
        x = np.linspace(0, 8, 33)
        m = beams.macaulay
        line = (
            16 * x
            - 5 * m(x, 0, 2)
            + 5 * m(x, 3, 2)
            + 9 * m(x, 4.5, 0)
            + 29 * m(x, 6, 1)
        )
        found = diagrams(beams.overhanging_beam(), x)[1] / 1e3
        np.testing.assert_allclose(line, found, atol=1e-3)

    def test_residual_with_a_self_balancing_load(self):
        # Intensities w and -w have no resultant; the old moment sum divided by it.
        beam = beams.Beam(
            6.0,
            beams.EI_DEFAULT,
            ((0.0, "pin"), (6.0, "roller")),
            distributed=((1.0, 5.0, 10e3, -10e3),),
        )
        reactions = beams.solve_beam(beam)[-1]
        force, moment = beams.equilibrium_residual(beam, reactions)
        self.assertAlmostEqual(force, 0, delta=0.01)
        self.assertAlmostEqual(moment, 0, delta=0.05)


class MovingLoadTests(unittest.TestCase):
    def test_worst_position(self):
        z = np.linspace(0, 7, 1401)
        moment = beams.moving_moment(z, z) / 1e3
        np.testing.assert_allclose(moment, 108 * z - 12 * z**2, atol=1e-9)
        self.assertAlmostEqual(moment.max(), 243)
        self.assertAlmostEqual(z[moment.argmax()], 4.5)
        self.assertAlmostEqual(beams.moving_moment(5.0, 5.0) / 1e3, 240)

    def test_influence_line(self):
        value = beams.moving_moment(3.0, 3.0, loads=((0.0, 1.0),))
        self.assertAlmostEqual(value, 3 * 7 / 10)


class ExerciseTests(unittest.TestCase):
    def test_triangular_load(self):
        x = np.sqrt(12)
        self.assertAlmostEqual(12 * x - x**3 / 3, 27.7, delta=0.05)
        self.assertAlmostEqual(12 * 36 / 9 / np.sqrt(3), 27.7, delta=0.05)

    def test_overhang_with_uniform_load(self):
        r = 80 - 80 * 4 / 6
        self.assertAlmostEqual(r, 26.7, delta=0.05)
        self.assertAlmostEqual(r**2 / 20, 35.6, delta=0.05)
        self.assertAlmostEqual(r / 5, 5.33, delta=0.005)

    def test_couple_and_two_loads(self):
        couple = beams.Beam(
            8.0,
            beams.EI_DEFAULT,
            ((0.0, "pin"), (8.0, "roller")),
            couples=((3.0, 40e3),),
        )
        moment = diagrams(couple, [2.9999999, 3.0, 8.0])[1]
        np.testing.assert_allclose(moment / 1e3, [-15, 25, 0], atol=0.002)
        self.assertAlmostEqual((20 * 3 + 30 * 7.5) / 10, 28.5)
        self.assertAlmostEqual(
            21.5 * 5.25 - 20 * 2.25 - 3 * 0.25**2, 67.69, delta=0.005
        )


if __name__ == "__main__":
    unittest.main()
