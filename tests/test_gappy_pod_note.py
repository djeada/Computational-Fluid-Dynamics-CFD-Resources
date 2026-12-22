"""Every number quoted in the note on gappy POD."""

import importlib.util
import sys
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    """Import a script once per process, so that long simulations are shared."""
    key = "note_" + name.replace("/", "_")
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, SCRIPTS / name / "main.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]


script = load("algorithms/gappy_pod_reconstruction")
MODES = np.array([[1.0, 1, 1, 1], [1, 1, -1, -1]]).T / 2
FIELD = np.array([2.0, 2, 1, 1])


def fit(points, values):
    a = np.linalg.lstsq(MODES[points], np.asarray(values), rcond=None)[0]
    return a, MODES @ a


class HandExampleTests(unittest.TestCase):
    def test_two_points(self):
        a, field = fit([0, 2], [2, 1])
        np.testing.assert_allclose(a, [3, 1])
        np.testing.assert_allclose(field, FIELD)
        self.assertEqual(np.linalg.matrix_rank(MODES[[0, 1]]), 1)
        self.assertAlmostEqual(np.linalg.svd(MODES[[0, 2]])[1][-1], 0.71, places=2)

    def test_zeros_in_the_holes(self):
        a = MODES.T @ (FIELD * [1, 0, 1, 0])
        np.testing.assert_allclose(a, [1.5, 0.5])
        np.testing.assert_allclose(MODES @ a, [1, 1, 0.5, 0.5])

    def test_noisy_sensors(self):
        theta = MODES[:3]
        np.testing.assert_allclose(theta.T @ theta, [[0.75, 0.25], [0.25, 0.75]])
        np.testing.assert_allclose(theta.T @ [2.1, 1.9, 1.0], [2.5, 1.5])
        np.testing.assert_allclose(fit([0, 1, 2], [2.1, 1.9, 1.0])[0], [3, 1])
        self.assertAlmostEqual(np.linalg.svd(theta)[1][-1], 0.707, places=3)

    def test_part_outside_the_basis(self):
        truth = FIELD + 0.1 * np.array([1, -1, 0, 0])
        a, field = fit([0, 2], truth[[0, 2]])
        np.testing.assert_allclose(a, [3.1, 1.1])
        self.assertAlmostEqual(np.linalg.norm(field - truth), 0.2)
        outside = truth - MODES @ (MODES.T @ truth)
        self.assertAlmostEqual(np.linalg.norm(outside), 0.141, places=3)
        self.assertAlmostEqual(np.linalg.norm(outside) * 3**0.5, 0.245, places=3)


class ScriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        x = np.linspace(*script.X_RANGE, script.N_X)
        y = np.linspace(*script.Y_RANGE, script.N_Y)
        train = script.wake_snapshots(x, y, script.DT * np.arange(script.N_TRAIN))
        cls.pod = script.compute_pod(train)
        cls.modes, cls.mean = cls.pod.modes[:, : script.RANK], cls.pod.mean

    def test_basis(self):
        self.assertEqual(self.modes.shape, (5760, 10))
        self.assertAlmostEqual(self.pod.energy_fractions[:10].sum(), 0.956, places=3)

    def test_printed_results(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from tempfile import TemporaryDirectory

        text = StringIO()
        with TemporaryDirectory() as folder, redirect_stdout(text):
            script.main(["--no-show", "--output", folder])
        for line in (
            "full-data projection: 0.240",
            "50 % random gaps: 0.240",
            "QR 2.0, random 29.9",
            "p =  10: QR 0.325, random median 4.380",
            "p =  60: QR 0.285, random median 0.297",
            "lowest at r = 30 (0.177)",
            "1.006 (mean fill) -> 0.225",
            "gappy data: 0.242",
            "50 % hidden: error 0.250 (one region), 0.240 (scattered)",
            "70 % hidden: error 0.277 (one region), 0.241 (scattered)",
            "80 % hidden: error 0.310 (one region), 0.242 (scattered)",
            "90 % hidden: error 0.624 (one region), 0.242 (scattered)",
            "sigma_min 0.6452, 0.661",
            "sigma_min 0.3384, 0.502",
            "sigma_min 0.2135, 0.396",
            "sigma_min 0.0294, 0.285",
        ):
            self.assertIn(line, text.getvalue())


if __name__ == "__main__":
    unittest.main()
