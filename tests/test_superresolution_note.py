"""Numbers quoted in the note on super-resolution and flow cleansing."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "superresolution_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sr = load("algorithms/flow_superresolution")


class ScriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = sr.super_resolution_case()
        cls.error = {
            k: sr.relative_l2(cls.case[k], cls.case["truth"])
            for k in ("bicubic", "ridge", "lowpass", "sample")
        }

    def test_errors(self):
        for key, value in {
            "bicubic": 0.284,
            "ridge": 0.263,
            "lowpass": 0.257,
            "sample": 0.374,
        }.items():
            self.assertAlmostEqual(self.error[key], value, delta=0.0006)
        self.assertAlmostEqual(0.263 * np.sqrt(2), 0.372, places=3)

    def test_sample_agrees_with_the_data_and_has_the_spectrum(self):
        measured = sr.block_average(self.case["sample"])
        gap = sr.relative_l2(measured, self.case["coarse"])
        same = sr.relative_l2(sr.block_average(self.case["ridge"]), self.case["coarse"])
        self.assertLess(gap, 2.5 * same)
        self.assertLess(gap, 0.02)
        k, true = sr.energy_spectrum(self.case["truth"])
        high = k > 20
        for key, low, top in (("sample", 0.8, 1.25), ("ridge", 0, 0.2)):
            ratio = sr.energy_spectrum(self.case[key])[1][high].sum() / true[high].sum()
            self.assertTrue(low < ratio < top, (key, ratio))

    def test_energy_in_the_bands(self):
        k, true = sr.energy_spectrum(self.case["truth"])
        band = (k >= 8) & (k <= 16)
        for key, share in (("bicubic", 0.65), ("ridge", 0.95)):
            e = sr.energy_spectrum(self.case[key])[1]
            self.assertAlmostEqual(e[band].sum() / true[band].sum(), share, delta=0.006)
        self.assertAlmostEqual(true[k > 16].sum() / true.sum(), 0.069, delta=0.002)

    def test_other_data(self):
        table = sr.generalization_study(self.case["weights"])
        expected = [
            [0.592, 0.577, 0.576],
            [0.289, 0.269, 0.269],
            [0.086, 0.069, 0.069],
            [0.360, 0.415, 0.311],
        ]
        np.testing.assert_allclose(table, expected, atol=0.0006)

    def test_cleansing(self):
        case = sr.cleansing_case()
        self.assertEqual(case["rank_gd"], 4)
        self.assertAlmostEqual(case["tau"], 20.3, delta=0.05)
        np.testing.assert_allclose(case["errors"][[4, 40]], [0.146, 0.37], atol=0.005)
        np.testing.assert_allclose(
            case["pod"].singular_values[4:7], [19.4, 18.9, 15.5], atol=0.1
        )
        np.testing.assert_allclose(
            case["clean_singular_values"][4:6], [13, 12], atol=0.4
        )


class HandCalculationTests(unittest.TestCase):
    def test_wiener(self):
        w = 1 / 1.25
        self.assertAlmostEqual((1 - w) ** 2 + w**2 * 0.25, 0.2)
        w = 0.04 / 0.16
        self.assertAlmostEqual(w**2 * 0.16 / 0.04, 0.25)

    def test_remaining_noise(self):
        self.assertAlmostEqual(0.5 * np.sqrt(4 / 80), 0.11, places=2)
        self.assertAlmostEqual(0.3 * np.sqrt(10 / 500), 0.042, places=3)
        self.assertAlmostEqual(0.3 * np.sqrt(10 / 2000), 0.021, places=3)


if __name__ == "__main__":
    unittest.main()
