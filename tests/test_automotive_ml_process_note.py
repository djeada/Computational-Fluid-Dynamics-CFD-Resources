"""Numbers quoted in the overview of the automotive case study."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "automotive_ml_process_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class HandCalculationTests(unittest.TestCase):
    def test_worth_of_a_count(self):
        u = 130 / 3.6
        q = 0.6 * u**2
        force = q * 0.30 * 2.2
        np.testing.assert_allclose([u, q, force], [36.1, 782, 516], rtol=2e-3)
        self.assertAlmostEqual(force * u / 1e3, 18.6, places=1)
        self.assertAlmostEqual(q * 0.001 * 2.2, 1.7, places=1)
        self.assertAlmostEqual(q * 0.001 * 2.2 * u, 62, delta=0.5)

    def test_cost_of_the_datasets(self):
        self.assertEqual(88 * 4000, 352_000)
        self.assertEqual(40 * 1536, 61_440)
        self.assertAlmostEqual(61_440 * 500 / 1e6, 31, delta=0.5)
        self.assertAlmostEqual(61_440 / 88, 700, delta=5)
        self.assertAlmostEqual(3e6 / 88, 34_000, delta=100)
        self.assertEqual(round(3e6 / 61_440), 49)
        self.assertAlmostEqual(1 - 0.285 / 0.299, 0.05, delta=0.004)

    def test_errors(self):
        self.assertAlmostEqual(25 * np.sqrt(0.1), 8, delta=0.1)
        rng = np.random.default_rng(0)
        best = rng.standard_normal((20000, 100)).min(axis=1).mean()
        self.assertAlmostEqual(-5 * best, 12.5, delta=0.1)
        self.assertAlmostEqual(18 * np.sqrt(0.04), 3.6)
        self.assertAlmostEqual(1 - (3.6 / 6) ** 2, 0.64)

    def test_van(self):
        q = 0.6 * (100 / 3.6) ** 2
        self.assertAlmostEqual(q, 463, delta=0.1)
        self.assertAlmostEqual(q * 0.36 * 4, 667, delta=0.4)
        self.assertAlmostEqual(q * 0.36 * 4 * 100 / 3600, 18.5, places=1)
        self.assertAlmostEqual(q * 0.04 * 4e7 / 3.6e6, 206, delta=0.5)


if __name__ == "__main__":
    unittest.main()
