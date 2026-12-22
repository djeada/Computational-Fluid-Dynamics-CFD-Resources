"""Consistency of the small boundary-layer illustration scripts."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PLOTS = Path(__file__).resolve().parents[1] / "scripts/plots"


def load(name):
    spec = importlib.util.spec_from_file_location(
        "sketch_" + name, PLOTS / name / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class SketchTests(unittest.TestCase):
    def test_synthetic_data_satisfy_no_slip(self):
        # The noise used to be added at the wall as well, giving u(0) = 0.006 m/s.
        data = load("boundary_layer_problem")
        y, u0, _, _ = data.generate_data()
        self.assertEqual((y[0], u0[0]), (0, 0))
        self.assertAlmostEqual(u0[y > data.DELTA].mean(), 1, delta=0.01)

    def test_separation_sketch(self):
        sketch = load("flow_separation_boundary_layer")
        self.assertAlmostEqual(float(sketch.shape_factor(sketch.X_SEP)), -12)
        self.assertAlmostEqual(sketch.wall_slope(-12), 0)
        step = 1e-7
        for x in (-0.5, 0.0, 0.8):
            # The layer is continuous: the old sketch jumped to zero height at x = 0.
            edges = [float(sketch.boundary_layer_edge(x + s)) for s in (-step, step)]
            self.assertAlmostEqual(*edges, places=5)
            y = 0.4 * edges[0]
            psi = [float(sketch.stream_function(x, y + s)) for s in (-step, step)]
            u = sketch.outer_speed(x) * sketch.velocity(
                y / float(sketch.boundary_layer_edge(x)), float(sketch.shape_factor(x))
            )
            self.assertAlmostEqual((psi[1] - psi[0]) / (2 * step), u, places=5)
        self.assertLess(sketch.dividing_streamline(0.1), 0.05)
        self.assertGreater(sketch.dividing_streamline(1.0), 0.1)

    def test_profile_readmes(self):
        both = load("laminar_vs_turbulent_boundary_layer")
        eta = np.linspace(0.5, 0.99, 4901)
        ahead = both.laminar_profile(eta) > both.turbulent_profile(eta)
        self.assertAlmostEqual(eta[ahead][0], 0.85, places=2)
        power = load("boundary_layer_velocity_profile")
        y = np.logspace(np.log10(30), 3, 200)
        ratio = power.power_law_plus(y) / power.log_law(y)
        self.assertLess(abs(ratio - 1).max(), 0.08)


if __name__ == "__main__":
    unittest.main()
