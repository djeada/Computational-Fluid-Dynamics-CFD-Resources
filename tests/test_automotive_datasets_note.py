"""Numbers quoted in the note on dataset construction."""

import contextlib
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "automotive_datasets_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


data = load("algorithms/dataset_split_leakage")


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    def test_splits(self):
        rows, designs, new = data.split_study().mean(axis=0)
        np.testing.assert_allclose([rows, designs, new], [0.09, 2.84, 3.12], atol=0.006)
        self.assertEqual(data.N_DESIGNS * data.YAW.size, 660)

    def test_learning_curve(self):
        curve = data.learning_curve()
        np.testing.assert_allclose(curve[-1], [2.35, 1.27], atol=0.006)
        self.assertAlmostEqual(curve[0, 1], 4.5, delta=0.05)
        self.assertAlmostEqual(curve[3, 1], 2.1, delta=0.05)
        slope = np.polyfit(np.log(data.TRAIN_SIZES), np.log(curve[:, 1]), 1)[0]
        self.assertAlmostEqual(slope, -0.30, delta=0.005)
        self.assertAlmostEqual(np.sqrt(2.35**2 - 4), 1.23, places=2)

    def test_lost_runs(self):
        truth, (every, lost), limit, summary = data.lost_runs_study()
        self.assertAlmostEqual(summary[0][1], 1.39, delta=0.006)
        self.assertAlmostEqual(summary[1][1], 2.33, delta=0.006)
        top = truth >= np.quantile(truth, 0.9)
        self.assertAlmostEqual(data.rmse(lost[top], truth[top]), 2.7, delta=0.05)


class HandCalculationTests(unittest.TestCase):
    def test_numbers(self):
        self.assertEqual(3**13, 1_594_323)
        self.assertAlmostEqual(2 ** (1 / 0.30), 10, delta=0.1)
        self.assertAlmostEqual(9 / 109, 0.08, places=2)

    def test_exercise_learning_curve(self):
        a, b = np.sqrt(32), np.sqrt(12)
        p = np.log(a / b) / np.log(4)
        self.assertAlmostEqual(p, 0.354, places=3)
        self.assertAlmostEqual(400 * (b / 2) ** (1 / p), 1890, delta=15)
        q = np.log(1.5) / np.log(4)
        self.assertAlmostEqual(q, 0.292, places=3)
        self.assertAlmostEqual(400 * 2 ** (1 / q), 4300, delta=40)
        self.assertAlmostEqual(1 / np.sqrt(32), 0.18, places=2)


class OtherScriptTests(unittest.TestCase):
    def test_design_families(self):
        text = printed("plots/cross_design_generalization")
        for part in (
            "test X:   1.73  test Y:  26.79",
            "test X:   1.78  test Y:   3.40",
        ):
            self.assertIn(part, text)

    def test_sampling(self):
        text = printed("plots/design_space_distribution")
        for part in (
            "bin counts range 32-32",
            "bin counts range 21-43",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
