"""Numbers quoted in the note on free-body diagrams, and the fix in its script."""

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


beam = load("plots/fundamentals_free_body_diagram")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_crane(self):
        self.near(beam.boom_forces(3.0), [18.0, 15.0, 0], 0.05)
        self.near(beam.boom_forces(1.5), [9.0, 7.5, 5.0], 0.05)
        self.near([2 / 13**0.5, 3 / 13**0.5], [0.555, 0.832], 5e-4)
        t, ax, ay = beam.boom_forces(1.5)
        self.near(ay / ax, 1 / 1.5, 1e-12)  # aims at the point 1 m above the middle

    def test_beam(self):
        self.near(beam.beam_reactions(), [-10, 13.64, 18.68], 5e-3)
        self.near(20 * np.sin(np.pi / 3), 17.32, 5e-3)
        self.near(-8 * 13.64 + 5 * 17.32 + 1.5 * 15, 0, 0.05)

    def test_section_cut(self):
        self.near(beam.internal_forces(2.0), [10, 13.64, 27.3], [1e-9, 5e-3, 0.05])
        self.near(beam.internal_forces(6.5)[2], 22.4, 0.05)
        self.near(beam.moment_resultant_too_early(6.5), 28.0, 0.05)
        self.near(beam.internal_forces(8.0 - 1e-9)[2], 0, 1e-6)

    def test_antisymmetric_load_keeps_its_couple(self):
        # w from +6 to -6 kN/m over 6 m: no resultant, but a couple.
        _, a_y, b_y = beam.beam_reactions(6.0, (), ((0.0, 6.0, 6.0, -6.0),))
        x = np.linspace(0, 6, 60001)
        couple = np.trapezoid((6 - 2 * x) * x, x)
        self.near([a_y, b_y], [-couple / 6, couple / 6], 1e-6)
        self.near(b_y, -6, 1e-6)

    def test_exercises(self):
        p = 200 * 3 * 0.5 / (6 * np.sin(np.pi / 3))
        self.near([p, p / 200], [57.7, 0.289], [0.05, 5e-4])
        self.near([12 + 5, 12 * 2 + 5 * 4, 6 + 10], [17, 44, 16], 0)
        self.near(50 * 2**0.5, 70.7, 0.05)


if __name__ == "__main__":
    unittest.main()
