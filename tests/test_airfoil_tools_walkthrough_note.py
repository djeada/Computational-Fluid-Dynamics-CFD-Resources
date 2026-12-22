"""Check the numbers in the Airfoil Tools walkthrough."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_polars", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


section = load("algorithms/airplane_thin_airfoil_and_polar")


class PolarTest(unittest.TestCase):
    def test_reynolds_numbers(self):
        self.assertAlmostEqual(10 * 0.20 / 1.48e-5 / 1e5, 1.35, delta=0.005)
        self.assertAlmostEqual(6 * 0.20 / 1.48e-5, 81000, delta=100)
        self.assertAlmostEqual(25 * 0.9 / 1.48e-5 / 1e6, 1.52, delta=0.005)

    def test_quoted_table_values(self):
        rows = {
            re: {alpha: (cl, cd) for alpha, cl, cd in data}
            for re, data in section.XFOIL_2412.items()
        }
        for re, cd in ((2e5, 0.0114), (1e6, 0.0071)):
            self.assertAlmostEqual(rows[re][4][0], 0.71, delta=0.006)
            self.assertAlmostEqual(rows[re][4][1], cd, delta=5e-5)
        ratios = [cl / cd for cl, cd in rows[1e6].values()]
        self.assertAlmostEqual(max(ratios), 101, delta=1)
        self.assertEqual(section.SITE_BEST_RATIO[9][-1], 101.4)
        self.assertEqual(section.SITE_BEST_RATIO[5][-1], 87.0)
        self.assertEqual(section.SITE_BEST_RATIO[9][0], 32.5)
        self.assertEqual(section.SITE_BEST_RATIO[5][0], 34.6)

    def test_own_estimate_is_close_to_xfoil(self):
        for re, data in section.XFOIL_2412.items():
            for alpha, _, cd in data:
                if alpha in (2, 4, 6):
                    own = section.section_drag("2412", alpha, re)[1]
                    self.assertAlmostEqual(own / cd, 1, delta=0.35)

    def test_wing(self):
        _, cl, cd = np.array(section.XFOIL_2412[1e6]).T
        fine = np.linspace(cl[0], cl[-1], 3000)
        drag = section.PchipInterpolator(cl, cd)(fine)
        best = fine[np.argmax(fine / drag)]
        self.assertAlmostEqual(best, 0.75, delta=0.006)
        for ar, ratio, at in ((20, 48, 0.50), (7.5, 30, 0.34)):
            values = section.wing_ratio(fine, drag, ar)
            self.assertAlmostEqual(values.max(), ratio, delta=0.5)
            self.assertAlmostEqual(fine[values.argmax()], at, delta=0.006)

    def test_glider(self):
        weight = 0.6 * 9.81
        self.assertAlmostEqual(weight, 5.89, delta=0.005)
        for speed, cl in ((10, 0.27), (6, 0.74)):
            got = 2 * weight / (1.225 * speed**2 * 0.36)
            self.assertAlmostEqual(got, cl, delta=0.005)


class ExerciseTest(unittest.TestCase):
    def test_wing_of_a_glider(self):
        induced = 0.64 / (np.pi * 0.9 * 20)
        self.assertAlmostEqual(induced, 0.0113, delta=5e-5)
        self.assertAlmostEqual(0.8 / (0.008 + induced), 41, delta=0.5)
        self.assertAlmostEqual(0.0072 + induced, 0.0185, delta=5e-5)
        self.assertAlmostEqual(0.8 / (0.0072 + induced), 43, delta=0.3)
        self.assertAlmostEqual(section.wing_ratio(0.8, 0.008, 20), 41.4, delta=0.1)

    def test_interpolation(self):
        fraction = np.log(1.35) / np.log(2)
        self.assertAlmostEqual(fraction, 0.433, delta=5e-4)
        self.assertAlmostEqual(50 + fraction * 16.6, 57, delta=0.3)
        self.assertEqual((12 / 4) ** 2, 9)


if __name__ == "__main__":
    unittest.main()
