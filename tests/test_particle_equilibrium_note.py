"""Numbers quoted in the note on particle equilibrium."""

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


cab = load("plots/statics_cable_force_polygon")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_traffic_light(self):
        w = 20 * 9.81
        self.near(w / (2 * np.sin(np.radians([15, 5]))), [379, 1126], 0.5)
        theta, tension, sag = cab.elastic_cable(w, 5.0, 1e6)
        small = (w / 1e6) ** (1 / 3)
        self.near([small, np.degrees(theta)], [0.0581, 3.3], [5e-5, 0.05])
        self.near([tension, sag, tension / 5], [1690, 0.29, 338], [5, 5e-3, 0.5])
        self.near(0.5 * (w**2 * 1e6) ** (1 / 3), tension, 0.01 * tension)
        self.near(2 ** (2 / 3), 1.59, 5e-3)
        # The tension found satisfies both balance and elasticity.
        self.near(2 * tension * np.sin(theta), w, 1e-6)
        self.near(1e6 * (1 / np.cos(theta) - 1), tension, 1e-3)

    def test_two_cables(self):
        t = cab.two_cable_closed_form(981, np.radians(30), np.radians(45))
        self.near(t, [718, 880], 0.6)
        self.near(np.cos(np.pi / 6) / np.cos(np.pi / 4), 1.225, 5e-4)

    def test_three_cables(self):
        t = cab.concurrent_tensions(cab.ANCHORS, [0, 0, -500])
        self.near(t, [103, 267, 210], 0.55)
        self.near(t.sum(), 580, 1)
        self.near([t[1] / t[2], t[0] / t[2]], [1.271, 0.491], 1e-3)
        self.near([33**0.5, 46**0.5], [5.745, 6.782], 5e-4)
        push = cab.slack_push(cab.ANCHORS, 500).min()
        self.near(push, 74, 0.5)
        self.near(cab.concurrent_tensions(cab.ANCHORS, [push, 0, -500])[0], 0, 1e-9)

    def test_springs(self):
        w = 490.5
        series = 1 / (1 / 1000 + 1 / 1500)
        self.near(
            [w / 2500, w / series, series], [0.196, 0.818, 600], [5e-4, 5e-4, 1e-9]
        )
        self.near([w * 0.6, w * 0.4], [294, 196], 0.5)

    def test_exercises(self):
        theta, tension, _ = cab.elastic_cable(392.4, 5.0, 1e6)
        self.near([np.degrees(theta), tension], [4.2, 2680], [0.05, 10])
        theta, tension, _ = cab.elastic_cable(196.2, 5.0, 2e6)
        self.near([np.degrees(theta), tension], [2.6, 2127], [0.05, 5])
        self.near([tension / 10, tension / 1690], [213, 1.25], [0.5, 0.02])
        t = cab.concurrent_tensions([(3, 0, 4), (-2, 2, 5), (1, -3, 3)], [0, 0, -500])
        self.near(t, [126.6, 327.2, 165.5], 0.05)
        t = cab.concurrent_tensions([(-2, -1, 4), (2, -1, 4), (0, 2, 4)], [0, 0, -600])
        self.near(t, [229, 229, 224], 0.5)


if __name__ == "__main__":
    unittest.main()
