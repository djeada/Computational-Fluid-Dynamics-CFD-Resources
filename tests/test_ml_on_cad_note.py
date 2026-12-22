"""Every number quoted in notes/machine_learning/geometry/ml_on_cad.md."""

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
pca = load("algorithms/airfoil_shape_pca")


def volume(triangles, corners):
    return (
        sum(corners[a] @ np.cross(corners[b], corners[c]) for a, b, c in triangles) / 6
    )


class CadNoteTests(unittest.TestCase):
    def test_averages(self):
        study = rep.blend_study()
        areas = study["areas"]
        self.assertAlmostEqual(areas["parameters"], areas["coordinates"], places=3)
        self.assertLess(areas["distance field"], 0.5 * areas["parameters"])
        xs, _, phi = study["field"]
        self.assertAlmostEqual(xs[(phi < 0).any(axis=0)].max(), 0.36, places=2)

    def test_two_plates(self):
        t = 0.03
        for d in (0.05, 0.07):
            s = np.linspace(0, d, 11)
            mean = 0.5 * ((s - t) + (d - s - t))
            np.testing.assert_allclose(mean, (d - 2 * t) / 2)

    def test_class_function(self):
        psi = np.linspace(0, 1, 30_001)
        shape = np.sqrt(psi) * (1 - psi)
        self.assertAlmostEqual(psi[np.argmax(shape)], 1 / 3, places=4)
        self.assertAlmostEqual(shape.max(), 0.385, places=3)
        self.assertAlmostEqual(0.06 / shape.max(), 0.156, places=3)
        self.assertAlmostEqual((0.06 / shape.max()) ** 2 / 2, 0.012, places=3)

    def test_principal_components(self):
        text = (ROOT / "scripts/algorithms/airfoil_shape_pca/main.py").read_text()
        self.assertIn("def reconstruction_errors", text)
        import contextlib
        import io
        import tempfile

        out = io.StringIO()
        with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(out):
            pca.main(["--no-show", "--output", folder])
        lines = out.getvalue().splitlines()
        self.assertIn("0.998944", lines[2])
        self.assertIn("mean 4.40e-04", lines[2])
        self.assertIn("mean 1.24e-04", lines[3])

    def test_chamfer(self):
        true = np.array([(0, 0), (1, 0)], float)
        restored = np.array([(0, 0.1), (1, 0), (2, 0)])
        d2 = ((true[:, None] - restored) ** 2).sum(axis=-1)
        there, back = d2.min(axis=1).mean(), d2.min(axis=0).mean()
        self.assertAlmostEqual(there, 0.005)
        self.assertAlmostEqual(back, 0.337, places=3)
        self.assertAlmostEqual(there + back, 0.342, places=3)

    def test_equal_distance_different_pressure(self):
        study = rep.error_study()
        exact, bulge, ripple = (study[k] for k in ("exact", "bulge", "ripple"))
        self.assertAlmostEqual(bulge["distance"], 1e-3, delta=3e-5)
        self.assertAlmostEqual(ripple["distance"], 1e-3, delta=3e-5)
        self.assertAlmostEqual(bulge["cp_rms"], 0.009, places=3)
        self.assertAlmostEqual(ripple["cp_rms"], 0.17, places=2)
        peak = np.abs(ripple["cp"] - exact["cp"]).max()
        self.assertAlmostEqual(peak, 0.75, places=2)
        self.assertAlmostEqual(abs(bulge["lift"] - exact["lift"]), 0.009, delta=1e-3)
        self.assertAlmostEqual(abs(ripple["lift"] - exact["lift"]), 0.003, places=3)

    def test_panel_method(self):
        angle = np.linspace(0, 2 * np.pi, 161)
        circle = np.column_stack([np.cos(angle), np.sin(angle)])
        _, cp, lift = rep.panel_pressure(circle, 0.0)
        middle = 0.5 * (angle[1:] + angle[:-1])
        np.testing.assert_allclose(cp, 1 - 4 * np.sin(middle) ** 2, atol=1e-10)
        self.assertAlmostEqual(lift, 0)
        lift = rep.panel_pressure(rep.naca4("0001", 161), 4.0)[2]
        thin = 2 * np.pi * np.sin(np.radians(4))
        self.assertAlmostEqual(lift / thin, 1, delta=0.02)

    def test_tetrahedron(self):
        corners = np.vstack([np.zeros(3), np.eye(3)])
        faces = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]
        up = np.array([0, 0, 1])
        self.assertAlmostEqual(volume(faces, corners), 1 / 6)
        self.assertAlmostEqual(volume(faces, corners + up), 1 / 6)
        self.assertAlmostEqual(volume(faces[:3], corners), 0)
        self.assertAlmostEqual(volume(faces[:3], corners + up), -1 / 6)

    def test_exercises(self):
        from scipy.optimize import brentq

        def gap(x):
            root = 0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2
            half = 0.3 * (root + 0.2843 * x**3 - 0.1036 * x**4)
            return 0.06 / 0.16 * (0.8 * x - x**2) - 2 * half

        self.assertAlmostEqual(brentq(gap, 0.2, 0.4), 0.36, places=2)
        self.assertEqual(10_002 - 30_000 + 20_000, 2)
        self.assertAlmostEqual(4 * np.pi * 0.1 / 20, 0.063, places=3)
        penalty = 0.5 * (0.25 + 0.64 - 1 - np.log(0.64))
        self.assertAlmostEqual(penalty, 0.168, places=3)


if __name__ == "__main__":
    unittest.main()
