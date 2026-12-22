"""Numbers quoted in the note on deformation parameters."""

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
    name = "deformation_parameters_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


morphing = load("algorithms/vehicle_profile_morphing")


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    def test_lattice_reproduces_shifts(self):
        points = morphing.profile(50)
        weights = morphing.lattice_weights(points)
        np.testing.assert_allclose(weights.sum(axis=1), 1)

    def test_two_control_points(self):
        base = morphing.profile()
        moved = morphing.morph(base, "rear roof drop", 0.25)
        self.assertAlmostEqual(np.abs(moved - base).max(), 0.12, delta=0.001)

    def test_redundant_parameters(self):
        D = morphing.parameter_directions(morphing.profile())
        self.assertAlmostEqual(D[:, 0] @ D[:, 1], -0.87, delta=0.005)
        _, values, V = np.linalg.svd(D)
        np.testing.assert_allclose(values[[0, -1]], [1.54, 0.26], atol=0.005)
        self.assertAlmostEqual(values[0] / values[-1], 6, delta=0.1)
        self.assertAlmostEqual(np.sum(values**2), 6)
        # The weakest combination is mainly the first two parameters together.
        self.assertGreater(np.sum(V[-1, :2] ** 2), 0.9)
        self.assertGreater(V[-1, 0] * V[-1, 1], 0)


class HandCalculationTests(unittest.TestCase):
    def test_free_form_deformation(self):
        weight = lambda s: 2 * s * (1 - s) * 0.75**2  # noqa: E731
        self.assertAlmostEqual(weight(0.5), 0.281, places=3)
        self.assertAlmostEqual(100 * weight(0.25), 21, delta=0.1)
        self.assertAlmostEqual(40 / weight(0.5), 142, delta=0.3)
        self.assertAlmostEqual(40 / weight(0.5) * weight(0.9), 14.4, places=1)

    def test_radial_basis(self):
        r = np.exp(-1)
        w = np.linalg.solve([[1, r], [r, 1]], [10, 0])
        np.testing.assert_allclose(w, [11.57, -4.25], atol=0.006)
        self.assertAlmostEqual(np.exp(-0.25) * w.sum(), 5.7, places=1)
        self.assertAlmostEqual(10 * r, 3.7, places=1)

    def test_sobol_indices(self):
        v1, v2, v12 = 0.025**2 / 12, 0.005**2 / 12, 1e-4 / 144
        total = v1 + v2 + v12
        np.testing.assert_allclose(
            np.array([v1, v2, v1 + v12, v2 + v12]) / total,
            [0.949, 0.038, 0.962, 0.051],
            atol=6e-4,
        )
        self.assertAlmostEqual(total * 1e5, 5.49, places=2)
        self.assertAlmostEqual(9 / 13, 0.69, places=2)
        self.assertAlmostEqual((9 / 48) / (9 / 48 + 4 / 12), 0.36, places=2)

    def test_two_directions(self):
        c = 99 / 101
        values = np.linalg.svd(np.linalg.cholesky([[1, c], [c, 1]]), compute_uv=False)
        self.assertAlmostEqual(values[0] / values[1], 10)


class OtherScriptTests(unittest.TestCase):
    def test_sobol(self):
        text = printed("algorithms/sobol_sensitivity_analysis")
        for part in (
            "(exact 0.475), S_T = 0.585",
            "S_T = 0.000 (exact 0.000)",
            "N =   1024: MC error 0.0444, Sobol error 0.0028",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
