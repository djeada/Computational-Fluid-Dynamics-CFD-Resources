"""Numbers quoted in the note on rigid body equilibrium."""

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


sup = load("plots/statics_support_reactions")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_crane(self):
        self.near(sup.crane_reactions(4.0), [70, 330], 1e-9)
        self.near(sup.crane_reactions(7.5)[0], 0, 1e-9)
        self.near(sup.tipping_load([7.5, 15, 12.5]), [100, 50, 60], 1e-9)
        self.near(sup.crane_reactions(10.0, 60.0), [30, 330], 1e-9)

    def test_beam(self):
        a_x, a_y, b_y = sup.solve_reactions(*sup.example_beam()) / 1e3
        self.near([a_x, a_y, b_y], [0, 10.42, 14.58], 5e-3)

    def test_pole(self):
        t = 29**0.5 / 3
        self.near(
            [29**0.5, t, 8 * t / 29**0.5], [5.385, 1.795, 2.67], [5e-4, 5e-4, 5e-3]
        )

    def test_layouts(self):
        rollers = [("roller", (x, 0.0), (0.0, 1.0)) for x in (0, 3, 6)]
        self.assertEqual(sup.classify_supports(rollers)[1], 2)
        aimed = [("pin", (0.0, 0.0), None), ("roller", (6.0, 0.0), (1.0, 0.0))]
        self.assertEqual(sup.classify_supports(aimed)[1], 2)

    def test_inclined_link(self):
        force = [sup.inclined_link_reactions(d)[2] for d in (90, 30, 10, 1)]
        self.near(force, [5, 10, 29, 286], [1e-9, 1e-9, 0.5, 0.6])
        a_x, a_y, link = sup.inclined_link_reactions(10)
        self.near([a_x, a_y], [link * np.cos(np.radians(10)), 5], 1e-9)

    def test_unknown_support_is_refused(self):
        with self.assertRaises(ValueError):
            sup.classify_supports([("magnet", (0.0, 0.0), None)])

    def test_exercises(self):
        by = (18 * 3 + 80) / 6
        self.near([by, 28 - by, 9 - 27 / 3], [22.33, 5.67, 0], 5e-3)
        m = np.array([[1, 1, 1], [0, 0, 1], [0, 2, 1.0]])
        self.near(np.linalg.solve(m, [400, 200, 400]), [100, 100, 200], 1e-9)


if __name__ == "__main__":
    unittest.main()
