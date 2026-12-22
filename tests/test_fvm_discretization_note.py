"""Every number quoted in notes/numerical/fvm/discretization.md."""

import importlib.util
import unittest
from math import cos, radians, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1]
PATH = PATH / "scripts/plots/control_volume_stencil/main.py"
spec = importlib.util.spec_from_file_location("control_volume_stencil", PATH)
cv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cv)


class FaceTests(unittest.TestCase):
    def test_three_splits(self):
        s_f, d, g = np.array([0.1, 0]), np.array([0.2, 0.05]), np.array([4.0, 8.0])
        self.assertAlmostEqual(g @ s_f, 0.4)
        self.assertAlmostEqual(g @ d, 1.2)
        cosine = d @ s_f / np.linalg.norm(d) / np.linalg.norm(s_f)
        self.assertAlmostEqual(np.degrees(np.arccos(cosine)), 14, delta=0.05)
        lengths = {
            "minimum": 0.1 * cosine,
            "orthogonal": 0.1,
            "over-relaxed": 0.1 / cosine,
        }
        for approach, delta, k, along, correction in (
            ("minimum", (0.0941, 0.0235), (0.0059, -0.0235), 0.565, -0.165),
            ("orthogonal", (0.0970, 0.0243), (0.0030, -0.0243), 0.582, -0.182),
            ("over-relaxed", (0.1, 0.025), (0, -0.025), 0.600, -0.200),
        ):
            got_delta, got_k = cv.split_face_vector(s_f, d, approach)
            np.testing.assert_allclose(got_delta, delta, atol=5.1e-5)
            np.testing.assert_allclose(got_k, k, atol=5.1e-5)
            self.assertAlmostEqual(np.linalg.norm(got_delta), lengths[approach])
            part = np.linalg.norm(got_delta) / np.linalg.norm(d) * (g @ d)
            self.assertAlmostEqual(part, along, places=3)
            self.assertAlmostEqual(got_k @ g, correction, places=3)
            self.assertAlmostEqual(part + got_k @ g, 0.4)

    def test_drawn_cells(self):
        geometry = cv.face_geometry()
        self.assertAlmostEqual(geometry["angle"], 23.3, places=1)
        np.testing.assert_allclose(geometry["s_f"], [3.2, -0.7])
        np.testing.assert_allclose(geometry["d"], [2.252, 0.435], atol=5e-4)
        np.testing.assert_allclose(geometry["delta"], [3.50, 0.68], atol=5e-3)
        np.testing.assert_allclose(geometry["k"], [-0.30, -1.38], atol=5e-3)
        s_f, d = geometry["s_f"], geometry["d"]
        self.assertAlmostEqual(s_f @ s_f, 10.73, places=2)
        self.assertAlmostEqual(d @ s_f, 6.90, places=2)
        self.assertAlmostEqual(1 / cos(radians(23.3)), 1.09, places=2)


class ShearedMeshTests(unittest.TestCase):
    def test_mesh_is_closed_and_slanted(self):
        centres, faces = cv.sheared_mesh(4, 30)
        total = np.zeros_like(centres)
        for owner, neighbour, s_f, x_f in faces:
            total[owner] += s_f
            if neighbour >= 0:
                total[neighbour] -= s_f
                d = centres[neighbour] - centres[owner]
                cosine = d @ s_f / np.linalg.norm(d) / np.linalg.norm(s_f)
                self.assertAlmostEqual(cosine, cos(radians(30)))
        np.testing.assert_allclose(total, 0, atol=1e-14)

    def test_errors(self):
        for n, plain, corrected in ((8, 0.32, 0.029), (64, 0.34, 0.0006)):
            self.assertAlmostEqual(
                cv.solve_sheared(n, 45, correct=False)[0], plain, delta=5e-3
            )
            got = cv.solve_sheared(n, 45)[0]
            self.assertAlmostEqual(got / corrected, 1, delta=0.04)

    def test_orthogonal_mesh_needs_no_correction(self):
        plain = cv.solve_sheared(16, 0, correct=False)[0]
        self.assertAlmostEqual(plain, cv.solve_sheared(16, 0)[0])
        self.assertLess(plain, 5e-3)

    def test_which_split_converges(self):
        for approach, last in (("minimum", 30), ("orthogonal", 40)):
            self.assertIsNotNone(cv.solve_sheared(16, last, approach)[1])
            self.assertIsNone(cv.solve_sheared(16, last + 5, approach)[1])
        self.assertIsNotNone(cv.solve_sheared(16, 75)[1])


class SmallCalculationTests(unittest.TestCase):
    def test_least_squares(self):
        d = np.array([[1, 0], [0, 2], [-1, -1]])
        differences = np.array([4, 16, -12])
        np.testing.assert_allclose(d.T @ d, [[2, 1], [1, 5]])
        np.testing.assert_allclose(d.T @ differences, [16, 44])
        np.testing.assert_allclose(np.linalg.solve(d.T @ d, d.T @ differences), [4, 8])

    def test_harmonic_mean(self):
        self.assertAlmostEqual(2 / (1 / 50 + 1 / 0.04), 0.080, places=3)

    def test_source_iterations(self):
        self.assertAlmostEqual((sqrt(33) - 1) / 4, 1.1861, places=4)
        explicit, tangent, history = 1.0, 1.0, []
        for expected in (2, -4, -28):
            explicit = 1 + 3 - 2 * explicit**2
            self.assertEqual(explicit, expected)
            tangent = (4 + 2 * tangent**2) / (1 + 4 * tangent)
            history.append(tangent)
        np.testing.assert_allclose(history, [1.2, 1.18621, 1.18614], atol=5.1e-6)

    def test_triangle(self):
        s_f = np.array([[0, -2], [1, 2], [-1, 0]])
        x_f = np.array([[1, 0], [1, 0.5], [0, 0.5]])
        np.testing.assert_allclose(s_f.sum(axis=0), 0)
        self.assertAlmostEqual(0.5 * np.sum(x_f * s_f), 1.0)

    def test_rod(self):
        a = np.diag([300, 200, 200, 200, 300]).astype(float)
        a -= 100 * (np.eye(5, k=1) + np.eye(5, k=-1))
        t = np.linalg.solve(a, [200 * 100, 0, 0, 0, 200 * 500])
        np.testing.assert_allclose(t, [140, 220, 300, 380, 460])
        self.assertAlmostEqual(200 * (500 - t[-1]), 8000)
        self.assertAlmostEqual(200 * (t[0] - 100), 8000)


if __name__ == "__main__":
    unittest.main()
