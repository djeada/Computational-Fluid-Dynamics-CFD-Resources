"""Numbers quoted in the note on coupling methods for fluid-structure interaction."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(path):
    spec = importlib.util.spec_from_file_location(
        path.replace("/", "_"), ROOT / "scripts" / path / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fs = load("algorithms/fluid_loading_partitioned_fsi")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_small_example(self):
        a, rounds = 0.0, []
        for _ in range(6):
            a = (100 - 15 * a) / 10
            rounds.append(a)
        self.near(rounds, [10.0, -5.0, 17.5, -16.3, 34.4, -41.6], 0.051)
        self.near(np.array(rounds) - 4, [6.0, -9.0, 13.5, -20.3, 30.4, -45.6], 0.051)

    def test_stability_limit(self):
        for step in (0.01, 0.3, 3.0):
            self.assertLessEqual(fs.explicit_amplification(0.99, step), 1 + 1e-6)
            self.assertGreater(fs.explicit_amplification(1.05, step), 1.0005)

    def test_plate(self):
        m_a = fs.modal_added_mass(fs.N_NODES, fs.RHO_WATER)[0]
        self.near([m_a, m_a / 78.5], [572, 7.3], [0.5, 0.05])
        steps = {}
        for ratio in (0.95, 1.05, 7.28):
            w = fs.run("explicit", fs.RHO_WATER * ratio * 78.5 / m_a, blow_up=10.0)[0]
            steps[ratio] = (len(w), w.max())
        self.assertLess(steps[0.95][1], 1e-3)
        self.near(steps[1.05][0], 400, 1)
        self.near(steps[7.28][0], 11, 1)
        self.assertGreater(steps[7.28][1], 10)

    def test_who_has_to_worry(self):
        air = 1.2 / (np.pi / 0.5)
        self.near([air, air / 5.4], [0.19, 0.035], [0.005, 5e-4])
        k = np.pi / 0.05
        blood = 1000 / (k * np.tanh(k * 0.004))
        self.near([blood, blood / 0.55], [64.7, 118], [0.06, 0.5])
        self.near([2700 * 0.002, 1100 * 0.0005], [5.4, 0.55], 1e-9)

    def test_relaxation(self):
        membrane = fs.Membrane()
        factor = fs.iteration_factor(membrane, fs.FluidLayer(rho_f=fs.RHO_WATER))
        self.near([factor, 2 / (1 + factor)], [7.25, 0.24], 0.005)
        self.near([1 - 2.5 * w for w in (1, 0.4, 0.8)], [-1.5, 0, -1], 1e-12)

    def test_rounds(self):
        self.near([self.aitken[2][0], self.aitken[2].mean()], [29, 25], 0.5)
        self.near(fs.run("constant", n_steps=1)[2][0], 60, 0.5)
        # One later step needs 61 rounds; the old limit of 60 cut it off unnoticed.
        self.assertLess(fs.run("constant")[2].max(), fs.MAX_ITER)

    def test_transfer(self):
        fine, coarse = np.linspace(0, 1, 41), np.linspace(0, 1, 8)
        force, conservative, consistent = fs.transfer_loads(fine, coarse)
        self.near(conservative.sum(), force.sum(), 1e-12)
        self.near(1 - consistent.sum() / force.sum(), 0.09, 0.005)
        force, conservative, consistent = fs.transfer_loads(coarse, fine)
        self.near(conservative.sum(), force.sum(), 1e-12)
        self.near(consistent.sum() / force.sum(), 1, 0.002)
        self.assertTrue(np.any(conservative == 0))

    def test_moving_mesh(self):
        slow = fs.uniform_flow_on_moving_mesh(False)[2].max()
        half = fs.uniform_flow_on_moving_mesh(False, n_steps=400)[2].max()
        self.near([slow, slow / half], [0.06, 2], [0.002, 0.1])
        self.assertLess(fs.uniform_flow_on_moving_mesh(True)[2].max(), 1e-14)

    def test_exercises(self):
        self.near(1.1**100, 14000, 250)
        self.assertLessEqual(fs.explicit_amplification(0.8, 1.0), 1 + 1e-6)
        self.near(fs.explicit_amplification(1.1, 0.02), 1.1, 0.03)
        r0, a1 = 10.0, 1.0
        r1 = 10 - 2.5 * a1
        w1 = -0.1 * r0 / (r1 - r0)
        self.near([r1, w1, a1 + w1 * r1], [7.5, 0.4, 4], 1e-12)
        h = fs.interpolation_matrix(np.array([0.0, 1.0]), np.linspace(0, 1, 5))
        self.near(h.T @ np.ones(5), [2.5, 2.5], 1e-12)
        self.near(572 / 7850 * 1e3, 73, 0.5)
        self.near([1 / 1.02, 1.04 / 1.02], [0.980, 1.020], 5e-4)

    @classmethod
    def setUpClass(cls):
        cls.aitken = fs.run("aitken")
        cls.exact = fs.monolithic()

    def test_aitken_reaches_the_monolithic_solution(self):
        w = self.aitken[1]
        exact = self.exact
        self.near(np.abs(w - exact).max() / np.abs(exact).max(), 4.4e-9, 5e-10)


if __name__ == "__main__":
    unittest.main()
