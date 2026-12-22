"""Every number quoted in notes/numerical/surrogates/intro.md."""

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


rbf = load("algorithms/radial_basis_functions")
cross = load("plots/cross_design_generalization")
sobol = load("algorithms/sobol_sensitivity_analysis")


class SurrogatesIntroNoteTests(unittest.TestCase):
    def test_three_fits(self):
        x = np.linspace(0, 1, rbf.N_SAMPLES)
        x_new = np.linspace(0, 1, rbf.N_PREDICT)
        fits = rbf.compare_families(x, rbf.test_function(x), x_new)
        truth = rbf.test_function(x_new)
        errors = [np.sqrt(np.mean((v - truth) ** 2)) for v in fits.values()]
        for error, quoted in zip(errors, (3.70, 1.18, 0.30)):
            self.assertAlmostEqual(error, quoted, delta=0.0055)

    def test_leave_one_out_by_hand(self):
        a = np.array([[1, np.exp(-1)], [np.exp(-1), 1]])
        c = np.linalg.solve(a, [1, 2])
        np.testing.assert_allclose(c, (0.3056, 1.8876), atol=6e-5)
        self.assertAlmostEqual(np.linalg.inv(a)[0, 0], 1.1565, places=4)
        errors = rbf.leave_one_out(a, np.array([1.0, 2.0]))
        np.testing.assert_allclose(errors, (0.264, 1.632), atol=6e-4)
        self.assertAlmostEqual(errors[1], 2 - np.exp(-1))

    def test_formula_with_polynomial_block(self):
        rng = np.random.default_rng(0)
        x, y = np.sort(rng.random(7)), rng.random(7)
        p = np.column_stack([np.ones(7), x])
        a = np.abs(x[:, None] - x) ** 3
        full = np.block([[a, p], [p.T, np.zeros((2, 2))]])
        rhs = np.append(y, [0, 0])
        inverse = np.linalg.inv(full)
        fast = (inverse @ rhs)[:7] / np.diag(inverse)[:7]
        for i in range(7):
            keep = np.arange(9) != i
            w = np.linalg.solve(full[np.ix_(keep, keep)], rhs[keep])
            self.assertAlmostEqual(y[i] - full[i, keep] @ w, fast[i], places=8)

    def test_other_family(self):
        data = cross.make_datasets()
        models, table = cross.train_models(data)
        name = next(iter(models))
        self.assertAlmostEqual(models[name][1][0] * 1000, 2.1, places=1)
        self.assertAlmostEqual(table[name]["X"] * 1000, 1.7, places=1)
        self.assertAlmostEqual(table[name]["Y"] * 1000, 26.8, places=1)

    def test_dimensions(self):
        self.assertAlmostEqual(100 ** (-1 / 10), 0.63, places=2)
        study = rbf.dimension_study()
        table = np.array([study[d] for d in rbf.DIMENSIONS])
        self.assertAlmostEqual(table[0, 0], 0.005, delta=5e-4)
        self.assertAlmostEqual(table[1, 2], 0.026, delta=5e-4)
        self.assertAlmostEqual(table[2, 5], 0.042, delta=5e-4)
        self.assertAlmostEqual(table[2, 3], 0.18, delta=5e-3)
        self.assertAlmostEqual(table[3, 5], 0.35, delta=5e-3)
        self.assertGreater(table[3, 0], 1)
        # one_stage_sampling.md: 80 runs are 20 to 30% better than the mean
        self.assertTrue(all(0.69 < v < 0.83 for v in table[3, 2:4]))

    def test_exercises(self):
        self.assertEqual((3**5, 5**5, 3**5 * 4, 5**5 * 4), (243, 3125, 972, 12500))
        self.assertEqual([(d + 1) * (d + 2) // 2 for d in (5, 10, 20)], [21, 66, 231])
        y = np.array([0.80, 0.95, 1.10, 1.22, 1.30])
        e = np.array([0.82, 0.93, 1.12, 1.18, 1.31]) - y
        self.assertAlmostEqual(np.sqrt(np.mean(e**2)), 0.0241, places=4)
        self.assertAlmostEqual(np.mean(np.abs(e)), 0.022)
        r2 = 1 - np.sum(e**2) / np.sum((y - y.mean()) ** 2)
        self.assertAlmostEqual(r2, 0.982, places=3)
        slope = np.log(0.18 / 0.042) / np.log(4)
        self.assertAlmostEqual(slope, 1.05, places=2)
        self.assertAlmostEqual(512 * 4.2 ** (1 / slope), 2000, delta=30)


if __name__ == "__main__":
    unittest.main()
