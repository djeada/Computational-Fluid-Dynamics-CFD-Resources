"""Numbers quoted in the note on learned turbulence closures."""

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
    name = "ml_turbulence_closures_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


stress = load("algorithms/reynolds_stress_conditioning")


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    def test_centre_errors_follow_the_formula(self):
        for re_tau, change in ((1000, 4.8), (5200, 25.8)):
            y, u, explicit, implicit = stress.perturbed_channel(re_tau)
            self.assertAlmostEqual(explicit[-1] - u[-1], change, delta=0.06)
            formula = 0.01 * (re_tau / 2 - u[-1])
            self.assertAlmostEqual(explicit[-1] - u[-1], formula, places=4)
            self.assertLess(np.max(implicit[1:] / u[1:]), 1.01)
        self.assertAlmostEqual(stress.channel(1000)[1][-1], 20.6, delta=0.05)
        errors = stress.centre_errors(np.array([1000, 5200]))
        np.testing.assert_allclose(errors[:, 0], [0.233, 1.045], atol=0.001)
        np.testing.assert_allclose(errors[:, 1], [0.0057, 0.0064], atol=5e-5)

    def test_rotation(self):
        raw, tensor = stress.rotation_study(np.radians([0, 45])).T
        np.testing.assert_allclose(raw, [0, 1.19], atol=0.005)
        np.testing.assert_allclose(tensor, 0, atol=1e-12)

    def test_realizability(self):
        limit = 1 / (3 * stress.C_MU)
        self.assertAlmostEqual(limit, 3.7, places=2)
        self.assertAlmostEqual(float(stress.plane_strain_stresses(limit)[0]), 0)


class HandCalculationTests(unittest.TestCase):
    def test_exercises(self):
        self.assertAlmostEqual(2 * (0.02 * 20 / 0.002 + 20), 440)
        g = np.zeros((3, 3))
        g[0, 1] = 2.5
        np.testing.assert_allclose(np.diag(stress.basis(g)[1]), [-3.125, 3.125, 0])
        S, k, eps = 400, 6, 500
        self.assertAlmostEqual(S * k / eps, 4.8)
        value = float(stress.plane_strain_stresses(4.8)[0])
        self.assertAlmostEqual(value, -0.197, places=3)
        self.assertAlmostEqual(k / (3 * S), 0.0050)
        self.assertAlmostEqual(0.09 * k**2 / eps, 0.00648)


class OtherScriptTests(unittest.TestCase):
    def test_learned_damping(self):
        text = printed("algorithms/learned_mixing_length_closure")
        for part in (
            "A+ = 24.83",
            "max|dD| = 0.939, max|du+| (y+ <= 100) = 6.23, (y+ <= 1000) = 6.43",
            "max|dD| = 0.076, max|du+| (y+ <= 100) = 0.21, (y+ <= 1000) = 0.21",
            "max|dD| = 0.048, max|du+| (y+ <= 100) = 0.19, (y+ <= 1000) = 3.08",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
