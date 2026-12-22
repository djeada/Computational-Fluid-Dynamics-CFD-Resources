"""Every number quoted in notes/numerical/surrogates/one_stage_sampling.md."""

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


plans = load("plots/sampling_strategies_comparison")


class OneStageSamplingNoteTests(unittest.TestCase):
    def test_nine_point_table(self):
        rows = ((0.5, 2.10, 0.0610), (0.248, 4.16, 0.0063), (0.351, 2.99, 0.0038), (0.167, 5.98, 0.0104))  # fmt: skip
        for x, row in zip(plans.nine_point_designs().values(), rows):
            self.assertAlmostEqual(plans.min_pairwise_distance(x), row[0], delta=6e-4)
            self.assertAlmostEqual(plans.phi_p(x), row[1], delta=6e-3)
            cd2 = plans.centred_l2_discrepancy(x) ** 2
            self.assertAlmostEqual(cd2, row[2], delta=6e-5)
        self.assertAlmostEqual(np.sqrt(0.0432 / 0.0038), 3.4, places=1)

    def test_random_points(self):
        # E[CD^2] = ((5/4)^d - (13/12)^d) / N for independent uniform points
        self.assertAlmostEqual((1.25**2 - (13 / 12) ** 2) / 9, 0.0432, places=4)
        rng = np.random.default_rng(1)
        mean = np.mean([plans.centred_l2_discrepancy(rng.random((9, 2))) ** 2 for _ in range(20000)])  # fmt: skip
        self.assertAlmostEqual(mean, 0.0432, delta=5e-4)

    def test_discrepancy_formula(self):
        x = plans.nine_point_designs()["Halton"]
        a = np.abs(x - 0.5)
        d = np.abs(x[:, None] - x)
        value = (
            (13 / 12) ** 2
            - 2 / 9 * np.sum(np.prod(1 + a / 2 - a**2 / 2, axis=1))
            + np.sum(np.prod(1 + a[:, None] / 2 + a / 2 - d / 2, axis=2)) / 81
        )
        self.assertAlmostEqual(value, plans.centred_l2_discrepancy(x) ** 2)

    def test_hand_example_and_plans(self):
        x = plans.nine_point_designs()["Random Latin hypercube"]
        np.testing.assert_allclose(x[:2], [(0.167, 0.5), (0.944, 0.167)], atol=5e-4)
        self.assertEqual((3**6, 4**6), (729, 4096))
        # nine runs, four inputs, every pair of inputs fills the 3 x 3 grid
        oa = np.array([(a, b, (a + b) % 3, (a + 2 * b) % 3) for a in range(3) for b in range(3)])  # fmt: skip
        for i in range(4):
            for j in range(i):
                self.assertEqual(len({tuple(r) for r in oa[:, (i, j)]}), 9)

    def test_large_designs(self):
        ns, disc = plans.discrepancy_study()
        self.assertAlmostEqual(
            disc["Random"][-1] / disc["Scrambled Sobol"][-1], 21, delta=0.6
        )
        x = plans.sample("Random", 32)
        self.assertEqual(np.sum(plans.stratum_counts(x, 32)[0] == 0), 8)
        self.assertAlmostEqual(plans.min_pairwise_distance(x), 0.015, places=3)

    def test_exercises(self):
        self.assertAlmostEqual(np.log(1e4) ** 2 / 1e4, 0.0085, places=4)
        self.assertAlmostEqual(np.log(1e4) ** 10 / 1e4 / 1e5, 4.4, places=1)
        x = plans.nine_point_designs()["Random Latin hypercube"]
        self.assertAlmostEqual(plans.phi_p(x, 2), 14.08, places=2)
        self.assertAlmostEqual(plans.phi_p(x), 4.157, places=3)
        self.assertAlmostEqual(1 / plans.min_pairwise_distance(x), 4.025, places=3)
        halton = plans.nine_point_designs()["Halton"]
        np.testing.assert_allclose(halton[2:4], [(0.75, 1 / 9), (0.125, 4 / 9)])
        self.assertAlmostEqual(np.linalg.norm(halton[0] - halton[3]), 0.391, places=3)

    def test_exhaustive_search(self):
        """No order of nine intervals beats sqrt(10)/9: depth-first search."""

        def extend(perm, limit):
            if len(perm) == 9:
                return 1
            i = len(perm)
            return sum(
                extend(perm + [v], limit)
                for v in range(9)
                if v not in perm
                and all(
                    (i - j) ** 2 + (v - w) ** 2 >= limit for j, w in enumerate(perm)
                )
            )

        self.assertEqual(extend([], 11), 0)
        self.assertEqual(extend([], 10), 2)


if __name__ == "__main__":
    unittest.main()
