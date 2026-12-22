"""Numbers quoted in the note on output data."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import t as student_t

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "output_data_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


signal = load("algorithms/force_signal_averaging")
AREA = 2.2
PARTS = np.array([[-1.4, 0.30], [-0.8, -0.10], [0.7, -0.15], [1.5, -0.12]])


def interval(means):
    n = len(means)
    s = np.std(means, ddof=1)
    return np.mean(means), s, student_t.ppf(0.975, n - 1) * s / np.sqrt(n)


class ScriptTests(unittest.TestCase):
    def test_coverage(self):
        rows = signal.coverage_study(np.array([10, 20, 40]))
        np.testing.assert_allclose(rows[:, 0], 0.2, atol=0.03)
        np.testing.assert_allclose(rows[:, 1], [0.79, 0.89, 0.92], atol=0.012)

    def test_actual_scatter_follows_the_formula(self):
        rows = signal.coverage_study(np.array([80]))
        self.assertAlmostEqual(rows[0, 4] / signal.exact_half_width(80), 1, delta=0.06)


class HandCalculationTests(unittest.TestCase):
    def test_drag_of_four_parts(self):
        shares = -PARTS[:, 0] * PARTS[:, 1] / AREA
        np.testing.assert_allclose(shares, [0.191, -0.036, 0.048, 0.082], atol=0.0006)
        self.assertAlmostEqual(shares.sum(), 0.284, places=3)
        self.assertAlmostEqual(PARTS[:, 0].sum(), 0)
        self.assertAlmostEqual(0.01 * 1.5 / AREA, 0.0068, places=4)
        self.assertAlmostEqual(0.0002 * 1.5 / AREA * 1e3, 0.1, places=1)
        self.assertAlmostEqual(0.02 * 1.5 / AREA * 1e3, 14, delta=0.4)

    def test_blocks(self):
        mean, s, half = interval([301, 298, 303, 300, 297, 302, 299, 304, 300, 296])
        np.testing.assert_allclose([mean, s, half], [300, 2.58, 1.8], atol=0.05)
        mean, s, half = interval([281, 284, 279, 285, 281])
        np.testing.assert_allclose([mean, s, half], [282, 2.45, 3.0], atol=0.05)

    def test_exercises(self):
        self.assertAlmostEqual(0.04 * 0.7 / AREA - 0.01 * 1.5 / AREA, 0.0059, places=4)
        self.assertAlmostEqual(0.2 * 0.05 / AREA, 0.0045, places=4)
        self.assertAlmostEqual(0.03 / np.sqrt(150) * 1.5 / AREA, 0.0017, places=4)
        self.assertAlmostEqual(np.sqrt(0.02), 0.14, places=2)


if __name__ == "__main__":
    unittest.main()
