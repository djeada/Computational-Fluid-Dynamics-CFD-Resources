"""Numbers quoted in the note on generating CFD training data."""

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
    name = "generating_cfd_datasets_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


signal = load("algorithms/force_signal_averaging")


def friction_velocity(u, length, nu=1.5e-5):
    return u * np.sqrt(0.026 / (u * length / nu) ** (1 / 7) / 2)


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    def test_transient(self):
        t, drag = signal.drag_signals(
            100.0, 1, np.random.default_rng(signal.SEED), transient=True
        )
        self.assertAlmostEqual(drag[0].mean(), 302.2, delta=0.05)
        kept = drag[0][t >= 20]
        self.assertAlmostEqual(kept.mean(), 300.8, delta=0.05)
        self.assertAlmostEqual(signal.batch_half_width(kept), 1.5, delta=0.05)

    def test_averaging_time(self):
        self.assertAlmostEqual(2 * (1.96 * 4 / 1.5) ** 2, 55, delta=0.5)
        self.assertAlmostEqual(2 * (1.96 * 4 / 0.75) ** 2, 219, delta=0.5)
        self.assertAlmostEqual(signal.exact_half_width(54.6), 1.5, places=2)
        self.assertAlmostEqual(1.6 * (1.96 * 3) ** 2, 55, delta=0.5)


class HandCalculationTests(unittest.TestCase):
    def test_first_cell(self):
        u = friction_velocity(38.9, 4)
        self.assertAlmostEqual(u, 1.40, places=2)
        self.assertAlmostEqual(1.5e-5 / u * 1e3, 0.0107, places=4)
        self.assertAlmostEqual(0.75e-3 * u / 1.5e-5, 70, delta=0.2)
        height = 2 * 1.5e-5 / u
        layers = np.log(1 + 0.05 * 0.2 / height) / np.log(1.2)
        self.assertAlmostEqual(layers, 34, delta=0.5)
        self.assertAlmostEqual(friction_velocity(30, 4), 1.10, places=2)
        self.assertAlmostEqual(
            0.5e-3 * friction_velocity(30, 4) / 1.5e-5, 37, delta=0.5
        )

    def test_grids(self):
        self.assertAlmostEqual((20 / 7.5) ** (1 / 3), 1.39, places=2)
        self.assertAlmostEqual((31.5 / 21.3) ** (1 / 3), 1.14, places=2)
        self.assertAlmostEqual(0.018 * 316, 6, delta=0.4)
        r = 4 ** (1 / 3)
        self.assertAlmostEqual(306 - 6 / (r**2 - 1), 302.1, places=1)
        self.assertAlmostEqual(306 - 6 / (r - 1), 295.8, places=1)

    def test_blockage(self):
        self.assertAlmostEqual(2.2 / 200, 0.011)
        self.assertAlmostEqual(300 * ((1 / (1 - 0.011)) ** 2 - 1), 7, delta=0.4)

    def test_two_methods(self):
        difference = [12, 11, 13, 12, 10, 12, 13]
        self.assertAlmostEqual(np.mean(difference), 11.9, places=1)
        self.assertAlmostEqual(np.std(difference, ddof=1), 1.1, places=1)


class OtherScriptTests(unittest.TestCase):
    def test_duct(self):
        text = printed("plots/comparing_grid_convergence")
        for part in (
            "flow rate -18.028%",
            "flow rate -4.898%",
            "flow rate -1.256%",
            "-3.29% -8.16% -25.00% -55.34%",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
