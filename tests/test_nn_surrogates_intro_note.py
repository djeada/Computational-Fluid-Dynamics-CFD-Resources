"""Every number quoted in notes/machine_learning/neural_networks/intro.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


rep = load("plots/surrogate_input_representations")
lp = load("plots/ml_learning_paradigms")


class SurrogatesIntroNoteTests(unittest.TestCase):
    def test_lost_trailing_edge(self):
        outline = rep.naca4()
        half = len(outline) // 2
        thickness = outline[:half, 1] - outline[: -half - 1 : -1, 1]
        x = outline[:half, 0]
        thin = x[(thickness < rep.GRID_SPACING) & (x > 0.5)].min()
        self.assertAlmostEqual(1 - thin, 0.09, delta=0.01)
        self.assertAlmostEqual(5 / 128, 0.04, places=2)

    def test_errors(self):
        self.assertAlmostEqual(np.sqrt(0.8 * 1e-4 + 0.2 * 1e-2), 0.046, places=3)
        self.assertAlmostEqual(np.sqrt(0.01 * 1e-4 + 0.99 * 1e-2), 0.100, places=3)
        self.assertAlmostEqual(0.03 * 0.300 / 1e-4, 90)
        self.assertAlmostEqual((0.02 - -0.02) / 1e-4, 400)
        self.assertAlmostEqual(0.08 * 0.25, 0.02)
        self.assertAlmostEqual(0.80 * 0.25, 0.2)

    def test_cost(self):
        self.assertAlmostEqual(lp.break_even() * 500, 110_100)
        self.assertAlmostEqual(lp.break_even() / 10, 22, delta=0.1)
        self.assertEqual(40 * 2, 80)
        self.assertAlmostEqual(150 + 5000 / 512, 160, delta=0.5)  # Exercise 2
        self.assertAlmostEqual(150 * 512 + 5000, 81_800)
        self.assertAlmostEqual(2000 * 512 / 81_800, 12.5, places=1)

    def test_exercises(self):
        self.assertEqual(9 * 128 + 129 * 128 + 129 * 64 + 65 * 2, 26_050)
        self.assertEqual(1 + 8 + 8 * 9 // 2, 45)
        width, jump, widths = 1, 1, []
        for _ in range(5):
            width += 4 * jump
            widths.append(width)
            width, jump = width + jump, 2 * jump
        self.assertEqual(widths, [5, 14, 32, 68, 140])
        drag = np.linspace(0.26, 0.34, 100_001)
        self.assertAlmostEqual(0.04 / 0.26, 0.15, places=2)
        self.assertAlmostEqual(np.mean(np.abs(drag - 0.30)), 0.02, places=4)
        self.assertAlmostEqual(0.002 * np.sqrt(2), 0.0028, places=4)


if __name__ == "__main__":
    unittest.main()
