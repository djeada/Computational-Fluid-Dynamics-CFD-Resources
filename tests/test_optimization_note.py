"""Numbers quoted in the note on optimization."""

import contextlib
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import norm

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "optimization_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pad = load("algorithms/adjoint_slider_bearing")


def improvement(mean, spread, best):
    z = (best - mean) / spread
    return (best - mean) * norm.cdf(z) + spread * norm.pdf(z)


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ratio, cls.taper_load = pad.best_taper()
        cls.start = pad.taper(cls.ratio)
        cls.final, _, cls.evaluations = pad.optimize(cls.start)

    def test_adjoint_matches_central_differences(self):
        gap = 1.5 + 0.4 * np.sin(np.arange(20.0))
        _, gradient = pad.load_and_gradient(gap)
        for i in range(gap.size):
            e = 1e-5 * (np.arange(gap.size) == i)
            slope = (pad.load(gap + e) - pad.load(gap - e)) / 2e-5
            self.assertAlmostEqual(gradient[i], slope, places=8)

    def test_optimum_is_rayleighs_step(self):
        # The exact load of the best taper, from the closed formula.
        m = self.ratio - 1
        exact = (np.log(1 + m) - 2 * m / (2 + m)) / m**2
        self.assertAlmostEqual(self.taper_load, exact, delta=2e-5)
        self.assertAlmostEqual(self.taper_load, 0.0267, places=4)
        self.assertAlmostEqual(pad.rayleigh_load(), 0.0344, places=4)
        self.assertAlmostEqual(pad.load(self.final), pad.rayleigh_load(), places=6)
        self.assertEqual(np.sum(self.final > 1.4), 72)
        self.assertAlmostEqual(self.final[:72].mean(), 1.87, delta=0.004)
        self.assertAlmostEqual(pad.RAYLEIGH_POSITION, 0.718, places=3)
        gain = pad.load(self.final) / self.taper_load - 1
        self.assertAlmostEqual(gain, 0.29, delta=0.005)
        self.assertLess(self.evaluations, 200)

    def test_difference_steps(self):
        exact = pad.difference_errors(self.start, 25)
        self.assertLess(exact.min(), 1e-5)
        noisy = pad.difference_errors(self.start, 25, noise=1e-6)
        self.assertAlmostEqual(noisy.min(), 0.012, delta=0.003)
        self.assertGreater(noisy[np.argmin(np.abs(pad.STEPS - 1e-6))], 100)

    def test_other_gaps(self):
        for g, better in ((0.28, False), (0.4, True), (2.0, True)):
            step = pad.off_design(self.final - 1, [g])[0]
            taper = pad.off_design(self.start - 1, [g])[0]
            self.assertEqual(step > taper, better)


class HandCalculationTests(unittest.TestCase):
    def test_two_gaps(self):
        gap = np.array([2.0, 2.0, 1.0, 1.0])
        value, gradient = pad.load_and_gradient(gap)
        self.assertAlmostEqual(pad.pressure(gap)[2], 1 / 18)
        self.assertAlmostEqual(value, 1 / 36)
        self.assertAlmostEqual(gradient[:2].sum(), -0.00926, places=5)

    def test_exercise_two_gaps(self):
        a = max(np.roots([2, -3, 0, -1]).real)
        self.assertAlmostEqual(a, 1.678, places=3)
        value = (a - 1) / 4 / (a**3 + 1)
        self.assertAlmostEqual(value, 0.0296, places=4)
        self.assertAlmostEqual(1 - value / pad.rayleigh_load(), 0.14, places=2)

    def test_exercise_step(self):
        h = np.sqrt(1e-4 / 0.05)
        self.assertAlmostEqual(h, 0.045, places=3)
        self.assertAlmostEqual(1e-4 / h + 0.05 * h, 0.0045, places=4)

    def test_expected_improvement(self):
        self.assertAlmostEqual(improvement(0.299, 0.0005, 0.3), 0.00100, places=5)
        self.assertAlmostEqual(improvement(0.310, 0.010, 0.3), 0.00083, places=5)
        self.assertAlmostEqual(improvement(0.302, 0.002, 0.3), 0.000167, places=6)

    def test_pareto(self):
        cd = np.array([0.27, 0.28, 0.30, 0.31])
        cl = np.array([0.16, 0.12, 0.08, 0.05])
        np.testing.assert_allclose(cd + 0.3 * cl, [0.318, 0.316, 0.324, 0.325])
        np.testing.assert_allclose(cd + 0.5 * cl, [0.35, 0.34, 0.34, 0.335])


class OtherScriptTests(unittest.TestCase):
    def test_model_guided_search(self):
        text = printed("algorithms/bayesian_optimization")
        for part in (
            "1D: median final gap BO 1.65e-07, random 5.59e-03",
            "2D: median final gap BO 5.88e-03, random 2.14e+00",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
