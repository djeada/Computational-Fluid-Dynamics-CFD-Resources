"""Numbers quoted in the note on particle image velocimetry."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "particle_image_velocimetry_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


piv = load("algorithms/piv_cross_correlation")


def median_score(value, neighbours, eps=0.1):
    neighbours = np.array(neighbours)
    m = np.median(neighbours)
    return abs(value - m) / (np.median(np.abs(neighbours - m)) + eps)


class ScriptTests(unittest.TestCase):
    def test_peak_locking_and_overlap(self):
        shifts = np.array([0.0, 0.25, 0.5, 0.75])
        small = piv.peak_locking_study((1.0,), shifts)[1.0]
        self.assertGreater(small[1], 0.015)
        self.assertLess(small[3], -0.015)
        wide = piv.peak_locking_study((2.8,), shifts)[2.8]
        self.assertLess(np.abs(wide).max(), 0.01)
        raw = piv.peak_locking_study((2.8,), shifts, correct_overlap=False)[2.8]
        self.assertLess(raw[2], -0.02)

    def test_amplitude_follows_the_sinc(self):
        waves = np.array([24.0, 64.0, 160.0])
        gain = piv.resolution_study((32,), waves)[32]
        self.assertAlmostEqual(gain[0], -0.28, delta=0.01)
        np.testing.assert_allclose(gain[1:], piv.window_gain(32, waves[1:]), atol=0.05)
        self.assertAlmostEqual(piv.window_gain(1, 4), 0.90, places=2)
        self.assertAlmostEqual(piv.window_gain(1, 2), 0.64, places=2)

    def test_main_case(self):
        frame1, frame2, true, _, _ = piv.make_case()
        result = piv.run_piv(frame1, frame2)
        medians = [piv.median_error(p, true) for p in result["passes"]]
        np.testing.assert_allclose(medians[::3], [0.108, 0.026], atol=0.0006)
        self.assertAlmostEqual(piv.rms_error(result["raw"], true), 1.6, delta=0.01)
        self.assertAlmostEqual(piv.rms_error(result["final"], true), 0.071, places=3)
        self.assertEqual(result["flagged"].sum(), 8)
        self.assertEqual(result["flagged"].size, 361)


class HandCalculationTests(unittest.TestCase):
    def test_peak_fits(self):
        self.assertAlmostEqual(piv.gaussian_subpixel(0.4, 0.9, 0.6), 0.167, places=3)
        self.assertAlmostEqual(0.5 * (0.4 - 0.6) / (0.4 - 1.8 + 0.6), 0.125)
        self.assertAlmostEqual(piv.gaussian_subpixel(0.55, 0.8, 0.2), -0.287, places=3)

    def test_median_test(self):
        around = [4.8, 4.9, 5.0, 5.0, 5.1, 5.2, 5.2, 12.0]
        self.assertAlmostEqual(median_score(6.0, around), 3.8)
        around = [2.0, 2.1, 2.1, 2.2, 2.3, 2.4, 2.4, 2.5]
        self.assertAlmostEqual(median_score(2.7, around), 1.8)
        self.assertAlmostEqual(median_score(2.7, [2.25] * 8), 4.5)

    def test_scales(self):
        self.assertAlmostEqual(8 / 20e3 / 0.5, 0.8e-3)
        self.assertAlmostEqual(0.1 / 8 * 0.5, 0.006, places=3)
        gradient = 0.1 / np.sqrt(2) / 16
        self.assertAlmostEqual(gradient, 0.0044, places=4)
        self.assertAlmostEqual(gradient / 0.8e-3, 5.5, places=1)
        self.assertAlmostEqual(8 / 12e3 / 40 * 1e6, 16.7, places=1)


if __name__ == "__main__":
    unittest.main()
