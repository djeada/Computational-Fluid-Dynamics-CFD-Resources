"""Every number quoted in notes/numerical/surrogates/adaptive_sampling.md."""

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


ada = load("algorithms/adaptive_sampling_kriging")


def mse(xs, x, theta=2.0):
    """Ordinary-kriging error divided by the variance."""
    xs = np.array(xs, float)
    inv = np.linalg.inv(np.exp(-theta * (xs[:, None] - xs) ** 2))
    r = np.exp(-theta * (x - xs) ** 2)
    return 1 - r @ inv @ r + (1 - inv.sum(axis=0) @ r) ** 2 / inv.sum()


class AdaptiveSamplingNoteTests(unittest.TestCase):
    def test_hand_example(self):
        rho, r = np.exp(-2), np.exp(-0.5)
        self.assertAlmostEqual(2 * r**2 / (1 + rho), 0.648, places=3)
        self.assertAlmostEqual(2 * r / (1 + rho), 1.0685, places=4)
        self.assertAlmostEqual(2 / (1 + rho), 1.7616, places=4)
        self.assertAlmostEqual(mse((0, 1), 0.5), 0.355, places=3)
        grid = np.linspace(0, 1, 101)
        self.assertAlmostEqual(grid[np.argmax([mse((0, 1), g) for g in grid])], 0.5)

    def test_one_dimensional_steps(self):
        fine, steps = ada.infill_steps()
        for step, x_new, error in zip(steps, (0.975, 0.655, 0.3775), (3.64, 1.46, 0.97)):  # fmt: skip
            self.assertAlmostEqual(step[-1], x_new, places=3)
            rms = np.sqrt(np.mean((step[1] - ada.forrester(fine)) ** 2))
            self.assertAlmostEqual(rms, error, places=2)

    def test_study(self):
        """The table (20 designs, about 30 s)."""
        sizes, errors, designs = ada.run_study()
        pick = [list(sizes).index(n) for n in (8, 16, 24, 32, 40)]
        rows = {
            "max_mse": (0.95, 0.88, 0.76, 0.71, 0.70),
            "loo_cv": (0.95, 0.70, 0.57, 0.43, 0.35),
            "lhs": (0.93, 0.64, 0.62, 0.50, 0.43),
        }
        for method, row in rows.items():
            np.testing.assert_allclose(errors[method].mean(axis=0)[pick], row, atol=0.006)  # fmt: skip
        last = {m: e[:, -1] for m, e in errors.items()}
        self.assertEqual(np.sum(last["loo_cv"] < last["lhs"]), 15)
        self.assertEqual(np.sum(last["max_mse"] < last["lhs"]), 2)
        self.assertAlmostEqual(1 - 0.345 / 0.429, 0.20, places=2)
        for method, edge, near in (("max_mse", 25, 1), ("loo_cv", 6, 13)):
            added = designs[method][ada.N_INITIAL :]
            self.assertEqual(np.sum(np.any((added < 0.01) | (added > 0.99), axis=1)), edge)  # fmt: skip
            distance = np.linalg.norm(added - ada.PEAK_CENTRE, axis=1)
            self.assertEqual(np.sum(distance < 0.2), near)

    def test_exercises(self):
        from math import comb

        from scipy.stats import norm

        def improvement(y, s):
            z = (1 - y) / s
            return (1 - y) * norm.cdf(z) + s * norm.pdf(z)

        for y, s, quoted in ((1.2, 0.3, 0.0453), (0.95, 0.05, 0.0542), (1.2, 0.4, 0.0791)):  # fmt: skip
            self.assertAlmostEqual(improvement(y, s), quoted, places=4)
        self.assertAlmostEqual(1 + 1 / 1.7616, 1.5677, places=4)
        self.assertAlmostEqual(mse((0, 1), 50), 1.5677, places=4)
        grid = np.linspace(0, 1, 10001)
        values = [mse((0, 0.5, 1), g) for g in grid]
        self.assertAlmostEqual(max(values), 0.0183, places=4)
        best = grid[np.argmax(values)]
        self.assertAlmostEqual(min(best, 1 - best), 0.2296, places=4)
        self.assertEqual(sum(comb(20, k) for k in range(15, 21)), 21700)
        self.assertAlmostEqual(21700 / 2**20, 0.021, places=3)


if __name__ == "__main__":
    unittest.main()
