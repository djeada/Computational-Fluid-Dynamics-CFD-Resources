"""Every number quoted in notes/numerical/surrogates/hierarchical_kriging.md."""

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


hk = load("algorithms/hierarchical_kriging_multifidelity")


class HierarchicalKrigingNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x_lf = np.linspace(0, 1, hk.N_LF)
        cls.fine = np.linspace(0, 1, hk.N_TEST)
        cls.good = hk.rmse_study(cls.x_lf, cls.fine)

    def test_scale_by_hand(self):
        y, f = np.array([1.2, 2.1, 3.3]), np.array([1.0, 2.0, 3.0])
        beta = f @ y / (f @ f)
        self.assertAlmostEqual(beta, 1.093, places=3)
        np.testing.assert_allclose(y - beta * f, (0.107, -0.086, 0.021), atol=6e-4)

    def test_test_function(self):
        difference = hk.f_high(self.fine) - 2 * hk.f_low(self.fine)
        np.testing.assert_allclose(difference, -20 * self.fine, atol=1e-10)
        r = np.corrcoef(hk.f_high(self.fine), hk.f_low(self.fine))[0, 1]
        self.assertAlmostEqual(r**2, 0.54, places=2)

    def test_four_samples(self):
        alone, low, both = hk.fit_models(self.x_lf, hk.X_HF_CLASSIC)
        self.assertAlmostEqual(hk.rmse(alone, self.fine), 5.62, places=2)
        self.assertAlmostEqual(hk.rmse(both, self.fine), 0.059, places=3)
        self.assertAlmostEqual(both.beta, 1.993, places=3)
        error = low.predict(self.fine) - hk.f_low(self.fine)
        self.assertAlmostEqual(np.sqrt(np.mean(error**2)), 0.028, places=3)

    def test_median_table(self):
        pick = [n - 3 for n in (3, 4, 6, 8, 10, 12)]
        alone = np.array(self.good["kriging"])[pick, 1]
        both = np.array(self.good["hk"])[pick, 1]
        np.testing.assert_allclose(alone, (4.96, 4.68, 2.66, 1.13, 0.198, 0.088), rtol=0.006)  # fmt: skip
        np.testing.assert_allclose(both, (4.98, 0.064, 0.055, 0.054, 0.047, 0.042), rtol=0.012)  # fmt: skip
        self.assertGreater(alone[-1], both[1])  # more than 12 runs are needed

    def test_fourteen_samples(self):
        self.addCleanup(setattr, hk, "N_HF_RANGE", hk.N_HF_RANGE)
        hk.N_HF_RANGE = (14,)
        study = hk.rmse_study(self.x_lf, self.fine)
        self.assertLess(study["kriging"][0][1], 0.01)
        self.assertAlmostEqual(study["hk"][0][1], 0.04, delta=0.002)

    def test_fixed_theta(self):
        fixed = hk.rmse_study(self.x_lf, self.fine, theta=hk.FIXED_THETA)
        self.assertAlmostEqual(fixed["hk"][0][1], 0.060, places=3)

    def test_misleading_model(self):
        trend = hk.Kriging(self.x_lf, hk.f_shifted(self.x_lf)).predict
        x = hk.X_HF_CLASSIC
        model = hk.Kriging(x, hk.f_high(x), trend=trend)
        self.assertAlmostEqual(model.beta, 1.56, places=2)
        self.assertAlmostEqual(hk.rmse(model, self.fine), 3.08, places=2)
        bad = hk.rmse_study(self.x_lf, self.fine, low=hk.f_shifted)
        bad = np.array(bad["hk"])[:, 1]
        alone = np.array(self.good["kriging"])[:, 1]
        self.assertAlmostEqual(bad[1], 5.55, places=2)
        self.assertTrue(np.all(bad[:5] > alone[:5]))

    def test_costs(self):
        self.assertAlmostEqual(4 + 11 / 10, 5.1)
        self.assertAlmostEqual(4 + 11 / 5, 6.2)
        self.assertAlmostEqual(11 / (12 - 4), 1.4, places=1)

    def test_exercises(self):
        self.assertAlmostEqual((2 + 15) / 10, 1.7)
        x = np.array([0, 0.5, 1])
        y, f = 2 * x + 0.5 * x * (1 - x), 2 * x
        inv = np.linalg.inv(np.exp(-10 * (x[:, None] - x) ** 2))
        beta = f @ inv @ y / (f @ inv @ f)
        self.assertAlmostEqual(beta, 1.0225, places=4)
        np.testing.assert_allclose(y - beta * f, (0, 0.1025, -0.0450), atol=6e-5)
        y_hat = beta * 0.5 + np.exp(-10 * (0.25 - x) ** 2) @ inv @ (y - beta * f)
        self.assertAlmostEqual(y_hat, 0.5639, places=4)
        self.assertAlmostEqual((y_hat - 0.5) / 0.09375, 0.68, places=2)
        self.assertEqual(6 * 200 + 32 * 25, 2000)


if __name__ == "__main__":
    unittest.main()
