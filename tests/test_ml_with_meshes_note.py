"""Every number quoted in notes/machine_learning/geometry/ml_with_meshes.md."""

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


mesh = load("algorithms/adaptive_mesh_sizing")


class MeshesNoteTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        phi, y = mesh.training_set(mesh.TRAIN_PECLET)
        cls.coef = mesh.fit_ridge(phi, y)
        cls.curves = {pe: mesh.error_curves(pe, cls.coef) for pe in (300, 3000)}
        cls.study = mesh.loop_study(cls.coef)

    def test_twenty_elements(self):
        curves = self.curves[300]
        ratio = curves["uniform"][2] / curves[mesh.ADAPTED][2]
        self.assertAlmostEqual(ratio, 350, delta=10)

    def test_element_error(self):
        x = np.linspace(0, 0.3, 20_001)
        error = np.trapezoid((0.5 * 7 * x * (0.3 - x)) ** 2, x)
        self.assertAlmostEqual(error, 0.3**5 * 7**2 / 120, places=9)

    def test_four_elements(self):
        def squared(n_first, n_second):
            first = n_first * (0.75 / n_first) ** 5
            return (first + n_second * (0.25 / n_second) ** 5 * 32**2) / 120

        self.assertAlmostEqual(32**0.4, 4)
        self.assertAlmostEqual(squared(2, 2), 6.4e-4, delta=6e-6)
        self.assertAlmostEqual(np.sqrt(squared(2, 2)), 0.025, places=3)
        self.assertAlmostEqual(squared(3, 1), 8.4e-3, delta=5e-5)
        self.assertAlmostEqual(np.sqrt(squared(3, 1)), 0.091, delta=6e-4)
        ratio = np.sqrt(squared(3, 1) / squared(2, 2))
        self.assertAlmostEqual(ratio, 3.6, places=1)
        self.assertAlmostEqual(np.sqrt(squared(1, 3)), 0.046, places=3)  # Exercise 1

    def test_loop(self):
        easy, hard = self.study[300], self.study[3000]
        loop = easy["from a uniform mesh"]
        self.assertAlmostEqual(loop[0], 0.08, places=2)
        self.assertAlmostEqual(loop[2], 1.2e-4, delta=1e-5)
        self.assertLess(easy["from the learned mesh"][0], loop[2])
        self.assertAlmostEqual(hard["from a uniform mesh"][-1], 0.23, places=2)
        repaired = hard["uniform, upwind estimate"][3]
        self.assertAlmostEqual(repaired, 4e-5, delta=5e-6)
        self.assertLess(repaired, hard["exact curvature"])
        worst = hard["from the learned mesh"].max()
        self.assertAlmostEqual(worst, 2.4e-4, delta=1e-5)

    def test_learned_mesh(self):
        inside, outside = self.curves[300], self.curves[3000]
        ratio = inside[mesh.LEARNED] / inside[mesh.ADAPTED]
        self.assertLess(ratio[1:].max(), 1.3)
        gain = inside["uniform"][1:] / inside[mesh.LEARNED][1:]
        self.assertGreater(gain.min(), 100)
        self.assertGreater(gain.max(), 1000)
        ratio = outside[mesh.LEARNED] / outside[mesh.ADAPTED]
        self.assertAlmostEqual(ratio.max(), 8.6, places=1)

    def test_choice_of_input(self):
        (good, scaled), (poor, plain) = mesh.input_study().values()
        self.assertAlmostEqual(poor / good, 4, delta=0.5)
        self.assertAlmostEqual(scaled[2], 1.2e-4, delta=1e-5)
        self.assertAlmostEqual(plain[2], 2e-3, delta=1e-4)

    def test_simple_rule(self):
        for pe, error in ((300, 4.6e-4), (3000, 2.7e-4)):
            start = 1 - 8 / pe
            outer = np.linspace(0, start, 21)
            nodes = np.append(outer, np.linspace(start, 1, 21)[1:])
            value = mesh.l2_error(nodes, mesh.solve_fem(nodes, pe), pe)
            self.assertAlmostEqual(value, error, delta=1e-5)

    def test_exercises(self):
        eta = np.array([0.8, 0.1, 0.5, 0.05, 0.3]) * (0.1, 2, 0.4, 1, 0.05)
        self.assertAlmostEqual(eta.sum(), 0.545)
        self.assertAlmostEqual(0.4 / eta.sum(), 0.73, places=2)
        self.assertLess(0.2 / eta.sum(), 0.6)
        self.assertAlmostEqual((1e-3 - 1e-4) / (0.1 - 1e-4), 0.009, places=3)
        self.assertAlmostEqual((1e-2 - 1e-4) / (0.1 - 1e-4), 0.099, places=3)
        self.assertAlmostEqual(np.sqrt(1.25), 1.12, places=2)
        self.assertAlmostEqual(500 / (np.sqrt(3) / 4), 1155, delta=0.5)
        ratio = np.sqrt(2.44e-3 / 1.73e-5)
        self.assertAlmostEqual(320 * ratio, 3800, delta=10)
        self.assertAlmostEqual(4 * ratio, 48, delta=0.6)
        curves = self.curves[300]
        self.assertAlmostEqual(curves["uniform"][-1], 2.44e-3, delta=1e-5)
        self.assertAlmostEqual(curves[mesh.ADAPTED][6], 1.73e-5, delta=1e-7)


if __name__ == "__main__":
    unittest.main()
