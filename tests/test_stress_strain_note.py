"""Recompute the numbers quoted in the strength of materials note stress_strain.md."""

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


mohr = load("algorithms", "materials_mohr_circle")
kirsch = load("plots", "materials_kirsch_hole")


class RodTests(unittest.TestCase):
    def test_rod_and_inclined_cut(self):
        sigma = 50000 / (np.pi * 20**2 / 4)
        self.assertAlmostEqual(sigma, 159.2, delta=0.05)
        normal, shear = mohr.inclined_plane(sigma, np.radians(40))
        self.assertAlmostEqual(normal, 93.4, delta=0.05)
        self.assertAlmostEqual(shear, 78.4, delta=0.05)
        self.assertAlmostEqual(sigma / 2, 79.6, delta=0.05)
        # The same cut by the general transformation (its shear has the opposite sense).
        same = mohr.transform(sigma, 0, 0, np.radians(40))
        self.assertAlmostEqual(same[0], normal)
        self.assertAlmostEqual(abs(same[2]), shear)

    def test_hooke_for_the_rod(self):
        strain = 159.155 / 200e3
        self.assertAlmostEqual(strain, 7.96e-4, delta=5e-7)
        self.assertAlmostEqual(strain * 2000, 1.59, delta=0.005)
        self.assertAlmostEqual(0.3 * strain * 20, 0.0048, delta=5e-5)
        self.assertAlmostEqual(200 / 2.6, 76.9, delta=0.05)


class PlateTests(unittest.TestCase):
    stress = (80, -40, 50)

    def test_traction_by_hand(self):
        n = np.array([np.cos(np.pi / 6), 0.5])
        t = np.array([[80, 50], [50, -40]]) @ n
        np.testing.assert_allclose(t, [94.3, 23.3], atol=0.05)
        self.assertAlmostEqual(t @ n, 93.3, delta=0.05)
        self.assertAlmostEqual(t @ [-0.5, n[0]], -27.0, delta=0.05)
        x, _, shear = mohr.transform(*self.stress, np.pi / 6)
        np.testing.assert_allclose([x, shear], [t @ n, t @ [-0.5, n[0]]])

    def test_circle(self):
        centre, radius = mohr.circle(*self.stress)
        self.assertEqual(centre, 20)
        self.assertAlmostEqual(radius, 78.1, delta=0.05)
        s1, s2, angle = mohr.principal(*self.stress)
        np.testing.assert_allclose([s1, s2], [98.1, -58.1], atol=0.05)
        self.assertAlmostEqual(np.degrees(angle), 19.9, delta=0.05)
        self.assertAlmostEqual(np.degrees(np.arctan(50 / 60)), 39.8, delta=0.05)

    def test_von_mises(self):
        value = np.sqrt(80**2 + 80 * 40 + 40**2 + 3 * 50**2)
        self.assertAlmostEqual(value, 137, delta=0.5)
        self.assertAlmostEqual(250 / value, 1.8, delta=0.05)

    def test_blocked_expansion(self):
        free = 200e3 * 12e-6 * 60
        self.assertAlmostEqual(free, 144)
        self.assertAlmostEqual(free / 0.7, 206, delta=0.5)
        self.assertAlmostEqual(free / 0.4, 360)
        self.assertAlmostEqual(1 / (1 - 0.3**2), 1.10, delta=0.005)

    def test_circle_of_zero_radius_can_be_drawn(self):
        import matplotlib.pyplot as plt

        fig = mohr.make_figure(60, 60, 0, 30)
        fig.canvas.draw()
        plt.close(fig)


class HoleTests(unittest.TestCase):
    def test_edge_and_decay(self):
        for r, value in ((1, 3.0), (2, 1.22), (3, 1.07), (5, 1.02)):
            self.assertAlmostEqual(kirsch.ligament_stress(r), value, delta=0.005)
        theta = np.linspace(0, np.pi, 7)
        hoop = kirsch.kirsch_polar(1.0, theta, 1.0, 1.0)[1]
        np.testing.assert_allclose(hoop, 1 - 2 * np.cos(2 * theta), atol=1e-12)

    def test_principal_direction_is_an_eigenvector(self):
        for x, y in ((1.2, 0.7), (-0.4, 1.3), (2.0, -1.0)):
            sx, sy, t = kirsch.kirsch_cartesian(x, y)
            values, vectors = np.linalg.eigh([[sx, t], [t, sy]])
            direction = np.ravel(kirsch.principal_direction(x, y))
            self.assertAlmostEqual(abs(direction @ vectors[:, 1]), 1, places=9)


class ExerciseTests(unittest.TestCase):
    def test_glue_line(self):
        sigma = 159.155
        angle = np.arcsin(80 / sigma) / 2
        self.assertAlmostEqual(80 / sigma, 0.503, delta=0.0005)
        self.assertAlmostEqual(np.degrees(angle), 15.1, delta=0.05)
        self.assertAlmostEqual(sigma * np.cos(angle) ** 2, 148.4, delta=0.05)
        self.assertAlmostEqual(sigma * np.sin(angle) ** 2, 10.8, delta=0.05)

    def test_strains(self):
        s = np.array([100, -50, 0.0])
        eps = (1.3 * s - 0.3 * s.sum()) / 200e3
        np.testing.assert_allclose(eps, [5.75e-4, -4e-4, -7.5e-5])
        self.assertAlmostEqual(eps.sum(), 1e-4)

    def test_plane_stress_state(self):
        self.assertAlmostEqual(mohr.transform(60, 20, 25, np.pi / 4)[0], 65)
        s1, s2, angle = mohr.principal(60, 20, 25)
        np.testing.assert_allclose([s1, s2], [72.0, 8.0], atol=0.05)
        self.assertAlmostEqual(np.degrees(angle), 25.7, delta=0.05)
        plane, _, absolute = mohr.max_shear(60, 20, 25)
        self.assertAlmostEqual(plane, 32.0, delta=0.05)
        self.assertAlmostEqual(absolute, 36.0, delta=0.05)
        self.assertAlmostEqual(250 / s1, 3.47, delta=0.005)
        vm = np.sqrt(s1**2 - s1 * s2 + s2**2)
        self.assertAlmostEqual(vm, 68.4, delta=0.05)
        self.assertAlmostEqual(250 / vm, 3.66, delta=0.01)
        self.assertAlmostEqual(absolute / plane, 1.12, delta=0.005)

    def test_biaxial_hole(self):
        hoop = np.linspace(0, np.pi, 181)
        value = 100 * (1 - 2 * np.cos(2 * hoop)) + 50 * (1 + 2 * np.cos(2 * hoop))
        self.assertAlmostEqual(value.max(), 250)
        self.assertAlmostEqual(value.min(), 50)


if __name__ == "__main__":
    unittest.main()
