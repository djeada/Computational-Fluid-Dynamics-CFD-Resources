"""Numbers quoted in the note on mesh datasets."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "dataset_of_meshes_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


morphing = load("algorithms/vehicle_profile_morphing")


def robust_score(values, x):
    m = np.median(values)
    return abs(x - m) / (1.4826 * np.median(np.abs(np.array(values) - m)))


def triangle_quality(points):
    return morphing.quality(np.array(points, float), np.array([[0, 1, 2]]))[0]


class ScriptTests(unittest.TestCase):
    def test_moving_the_mesh(self):
        points, cells, n = morphing.build_mesh()
        start = morphing.quality(points, cells).min()
        self.assertGreater(start, 0.3)
        shift = morphing.morph(points[:n], "roof height", 0.3) - points[:n]
        self.assertAlmostEqual(shift.max(), 0.20, delta=0.005)
        still = morphing.quality(morphing.move_mesh(points, n, shift, False), cells)
        self.assertEqual(np.sum(still <= 0), 33)
        moved = morphing.quality(morphing.move_mesh(points, n, shift), cells)
        self.assertAlmostEqual(moved.min(), start, delta=0.002)

    def test_first_inversion(self):
        low, high = morphing.morph_quality(np.array([0.10, 0.11]))[:, 0]
        self.assertGreater(low, 0)
        self.assertLess(high, 0)
        base = morphing.profile()
        rise = np.abs(morphing.morph(base, "roof height", 0.105) - base).max()
        self.assertAlmostEqual(rise, 0.07, delta=0.003)

    def test_thinning(self):
        even, curved = 1000 * morphing.thinning_study(np.array([50]))[0]
        self.assertAlmostEqual(even, 22, delta=0.5)
        self.assertAlmostEqual(curved, 3.4, delta=0.05)


class HandCalculationTests(unittest.TestCase):
    def test_angles(self):
        self.assertAlmostEqual(np.tan(np.radians(20)), 0.36, places=2)
        self.assertAlmostEqual(np.tan(np.radians(70)), 2.7, delta=0.05)

    def test_quality_of_triangles(self):
        self.assertAlmostEqual(
            triangle_quality([(0, 0), (1, 0), (0.5, np.sqrt(0.75))]), 1
        )
        self.assertAlmostEqual(
            triangle_quality([(0, 0), (1, 0), (0, 1)]), 0.866, places=3
        )
        self.assertAlmostEqual(
            triangle_quality([(0, 0), (10, 0), (0, 1)]), 0.171, places=3
        )
        self.assertLess(triangle_quality([(0, 0), (0, 1), (1, 0)]), 0)
        smallest = np.degrees(np.arctan(0.1))
        self.assertAlmostEqual((60 - smallest) / 60, 0.905, places=3)

    def test_chords(self):
        self.assertAlmostEqual(np.sqrt(8 * 5 * 0.001), 0.20)
        self.assertAlmostEqual(1000 * np.sqrt(8 * 0.010 * 0.001), 9, delta=0.1)
        R, s = 5.0, 2.0
        self.assertAlmostEqual(R - np.sqrt(R**2 - s**2 / 4), s**2 / 8 / R, places=2)

    def test_outliers(self):
        cells = [20.1, 20.4, 19.8, 20.0, 20.3, 13.2, 20.2]
        self.assertAlmostEqual(robust_score(cells, 13.2), 23, delta=0.3)
        mean, std = np.mean(cells), np.std(cells, ddof=1)
        np.testing.assert_allclose([mean, std], [19.14, 2.63], atol=0.006)
        self.assertAlmostEqual((mean - 13.2) / std, 2.3, places=1)
        angles = [61, 63, 62, 64, 62, 63, 69, 62]
        self.assertAlmostEqual(robust_score(angles, 69), 8.8, places=1)

    def test_storage(self):
        self.assertAlmostEqual(100e6 * 7 * 4 / 1e9, 2.8)


if __name__ == "__main__":
    unittest.main()
