"""The grid-convergence scripts and every number quoted in the V&V note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    path = SCRIPTS / name / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g = load("algorithms/grid_convergence_index")
mms = load("algorithms/method_of_manufactured_solutions")


class ClassificationTests(unittest.TestCase):
    def test_growing_changes_are_not_monotone_convergence(self):
        # The coarse-to-fine values 1.03, 1.02, 1.00 used to be called monotone.
        study = g.gci_study((1.00, 1.02, 1.03), (1.0, 2.0, 4.0))
        self.assertEqual(study["behaviour"], "diverging")
        self.assertTrue(np.isnan(study["gci_fine"]))
        order, _ = g.observed_order(1.00, 1.02, 1.03, 2.0, 2.0)
        self.assertAlmostEqual(order, 1)

    def test_other_cases(self):
        for order in (0.3, 1, 2):
            h = np.array([1.0, 1.4, 1.8])
            study = g.gci_study(3 + 0.1 * h**order, h)
            self.assertEqual(study["behaviour"], "monotone")
            self.assertAlmostEqual(study["p"], order, places=6)
        self.assertEqual(
            g.convergence_behaviour(0.325, 0.322, 0.330, 2, 2), "oscillatory"
        )


def manufactured_1d(n):
    """Middle value of -u'' = pi^2 sin(pi x) with central differences."""
    x = np.arange(1, n) / n
    a = 2 * np.eye(n - 1) - np.eye(n - 1, k=1) - np.eye(n - 1, k=-1)
    return np.linalg.solve(a, np.pi**2 * np.sin(np.pi * x) / n**2)[n // 2 - 1]


class NoteNumberTests(unittest.TestCase):
    def test_cancellation(self):
        exact = g.exact_wall_gradient()

        def deviation(n):
            return 100 * (g.wall_gradient(n, eps=g.WRONG_DIFFUSIVITY) / exact - 1)

        self.assertAlmostEqual(g.WRONG_DIFFUSIVITY / g.DIFFUSIVITY, 1 - 0.085)
        self.assertAlmostEqual(deviation(256), 9, delta=0.3)
        self.assertAlmostEqual(deviation(12), -1.4, places=1)
        self.assertGreater(deviation(16), 0)

    def test_manufactured_by_hand(self):
        errors = [manufactured_1d(n) - 1 for n in (2, 4, 8)]
        np.testing.assert_allclose(errors, [0.2337, 0.0530, 0.01295], atol=5e-5)
        self.assertAlmostEqual(np.log2(0.2337 / 0.0530), 2.14, places=2)
        self.assertAlmostEqual(np.log2(errors[1] / errors[2]), 2.03, places=2)
        self.assertAlmostEqual(0.0625 * 9.8696 * 0.7071, 0.4362, places=4)

    def test_careless_boundary(self):
        good, bad = ([mms.error_norms(n, o) for n in (8, 16, 32, 64)] for o in (2, 1))
        self.assertAlmostEqual(bad[2][1] / good[2][1], 16, delta=0.3)
        orders = mms.observed_orders([e[0] for e in bad])
        self.assertAlmostEqual(orders[0], 1.33, places=2)
        orders = mms.observed_orders([e[0] for e in good])
        self.assertTrue(all(1.97 < p < 2.0 for p in orders))

    def test_grid_study(self):
        exact = g.exact_wall_gradient()
        self.assertAlmostEqual(exact, 10.0005, places=4)
        values = [g.wall_gradient(n) for n in (64, 32, 16)]
        np.testing.assert_allclose(values, [9.9479, 9.8178, 9.4334], atol=5.1e-5)
        s = g.gci_study(values, (1, 2, 4))
        self.assertAlmostEqual(0.3844 / 0.1301, 2.954, delta=1.5e-3)
        self.assertAlmostEqual(s["p"], 1.56, places=2)
        self.assertAlmostEqual(s["phi_ext"], 10.0145, places=4)
        self.assertAlmostEqual(100 * s["gci_fine"], 0.84, places=2)
        self.assertAlmostEqual(100 * (1 - values[0] / exact), 0.53, delta=0.006)
        self.assertAlmostEqual(100 * (s["phi_ext"] / exact - 1), 0.14, places=2)
        values = [g.wall_gradient(n) for n in (1024, 512, 256)]
        self.assertAlmostEqual(g.gci_study(values, (1, 2, 4))["p"], 1.97, places=2)

    def test_drag_study(self):
        s = g.gci_study(g.CD_VALUES, g.representative_size(g.CD_CELLS))
        self.assertAlmostEqual(s["r21"], 1.39, places=2)
        self.assertAlmostEqual(s["r32"], 1.36, places=2)
        self.assertAlmostEqual(s["p"], 1.66, places=2)
        self.assertAlmostEqual(s["phi_ext"], 0.3159, places=4)
        self.assertAlmostEqual(100 * s["gci_fine"], 1.8, places=1)
        self.assertAlmostEqual(0.3205 * s["gci_fine"], 0.006, places=3)

    def test_pipe(self):
        self.assertAlmostEqual(5 * 0.004 * 1240, 25, delta=0.3)
        u = np.sqrt(12**2 + 25**2 + 15**2)
        self.assertAlmostEqual(u, 31.5, places=1)
        self.assertAlmostEqual(60 - 2 * u, -3, delta=0.1)
        self.assertAlmostEqual(60 + 2 * u, 123, delta=0.1)
        self.assertAlmostEqual(60 / 1180, 0.05, places=2)

    def test_exercises(self):
        errors = [1.42e-2, 6.21e-3, 2.89e-3, 1.39e-3]
        ratios = np.array(errors[:-1]) / errors[1:]
        np.testing.assert_allclose(ratios, [2.29, 2.15, 2.08], atol=5.1e-3)
        np.testing.assert_allclose(np.log2(ratios), [1.19, 1.10, 1.06], atol=6e-3)
        s = g.gci_study((100.7, 101.6, 105.2), (1, 2, 4))
        self.assertAlmostEqual(s["p"], 2)
        self.assertAlmostEqual(s["phi_ext"], 100.4)
        self.assertAlmostEqual(100 * s["gci_fine"], 0.37, places=2)
        u = np.sqrt(0.003**2 + 0.002**2 + 0.003**2)
        self.assertAlmostEqual(u, 0.0047, places=4)
        self.assertAlmostEqual(np.sqrt(2 * 0.001**2 + 0.002**2), 0.0024, places=4)
        limit = np.sqrt(400 - 144 - 225)
        self.assertAlmostEqual(limit, 5.6, places=1)
        self.assertAlmostEqual(100 * limit / 1240 / 5, 0.09, places=2)


if __name__ == "__main__":
    unittest.main()
