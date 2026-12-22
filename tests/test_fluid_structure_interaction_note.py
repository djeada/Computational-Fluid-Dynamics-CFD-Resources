"""Added mass, flutter and every number quoted in the FSI theory note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "fluid_structure_interaction_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


from math import log, pi, sqrt  # noqa: E402

fsi = load("algorithms/added_mass_and_flutter")


class ScriptTests(unittest.TestCase):
    def test_added_mass(self):
        self.assertAlmostEqual(fsi.added_mass(), 1, places=12)

    def test_flutter_speed_separates_steady_and_growing_motion(self):
        speed = fsi.flutter_speed()
        self.assertAlmostEqual(speed, 1.843, places=3)
        np.testing.assert_allclose(fsi.eigenvalues(0.999 * speed).real, 0, atol=1e-9)
        self.assertGreater(fsi.eigenvalues(1.001 * speed).real.max(), 0.01)
        self.assertEqual(fsi.flutter_speed(offset=0.0), np.inf)

    def test_divergence_is_where_the_stiffness_becomes_singular(self):
        _, stiffness = fsi.section_matrices(fsi.divergence_speed())
        self.assertAlmostEqual(np.linalg.det(stiffness), 0, places=12)
        self.assertAlmostEqual(fsi.divergence_speed(), 2.83, places=2)

    def test_motion_conserves_or_grows(self):
        speed = fsi.flutter_speed()
        self.assertLess(abs(fsi.motion(0.9 * speed)[1]).max(), 1.3)
        t, twist = fsi.motion(1.05 * speed)
        frequency = fsi.eigenvalues(1.05 * speed)[0].imag
        periods = t[abs(twist) > 100][0] * frequency / (2 * pi)
        self.assertLess(periods, 5)
        self.assertGreater(periods, 4)


class NoteNumberTests(unittest.TestCase):
    def test_added_mass_examples(self):
        self.assertAlmostEqual(1 - fsi.frequency_ratio(7.87), 0.06, places=2)
        self.assertAlmostEqual(1 - fsi.frequency_ratio(0.95), 0.30, places=2)

    def test_examples(self):
        self.assertAlmostEqual(5 * 0.8 * 3, 12)
        speed = fsi.flutter_speed()
        self.assertAlmostEqual(speed * 0.75 * 62.8, 87, delta=0.3)
        k = fsi.eigenvalues(0.9999 * speed).imag.mean() / speed
        self.assertAlmostEqual(k, 0.30, places=2)
        self.assertAlmostEqual(0.11 * 19 / 2.4, 0.9, delta=0.05)

    def test_exercises(self):
        self.assertAlmostEqual(0.2 * 0.5 / 0.05, 2.0)
        self.assertAlmostEqual(0.5 / (2.2 * 0.05), 4.5, delta=0.05)
        self.assertAlmostEqual(sqrt(2000 / 5) / 2 / pi, 3.18, places=2)
        self.assertAlmostEqual(4 / (2 * sqrt(10000)), 0.02)
        doubling = log(2) / 0.08
        self.assertAlmostEqual(doubling, 8.7, places=1)
        self.assertAlmostEqual(doubling * 3.18, 28, delta=0.5)
        self.assertAlmostEqual(1 - 0.4 * 2.5, 0)
        self.assertAlmostEqual(abs(1 - 0.8 * 2.5), 1)


if __name__ == "__main__":
    unittest.main()
