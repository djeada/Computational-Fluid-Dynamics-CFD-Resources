"""Every number quoted in notes/applied_mechanics/control_systems/stability_analysis.md."""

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


rl = load("algorithms/control_root_locus")
so = load("algorithms/control_second_order_response")


class ControlStabilityNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_root_locus(self):
        (point,) = rl.breakaway_points()
        self.quoted((point[0], -0.88, 0.005), (point[1], 4.06, 0.005))
        self.quoted(
            (rl.routh_critical_gain(), 70, 1e-6),
            (rl.crossing_frequency(70.0), 3.16, 0.005),
        )
        centroid, angles = rl.asymptotes()
        self.quoted((centroid, -7 / 3, 1e-9))
        np.testing.assert_allclose(np.sort(np.mod(angles, 360)), [60, 180, 300])
        roots = np.sort(np.roots([3, 14, 10]))
        self.quoted((roots[1], -0.880, 5e-4), (roots[0], -3.786, 5e-4))

    def test_four_gains(self):
        k = rl.damping_line_gain(0.5)
        p = rl.closed_loop_poles(k)
        self.quoted(
            (k, 11.4, 0.05),
            (p.real.max(), -0.714, 5e-4),
            (p.real.min(), -5.57, 0.005),
            (5.571 / 0.7143, 7.8, 0.05),
            (4 / 0.714, 5.6, 0.05),
        )
        t = np.linspace(0, 40, 40001)
        rise = {}
        for gain, settle, tol in ((4.0607, 6.8, 0.05), (k, 5.8, 0.05), (35.0, 11, 0.5)):
            m = so.step_metrics(t, rl.step_response(gain, t))
            rise[gain] = m["rise_time"]
            self.quoted((m["settling_time"], settle, tol))
            if gain == k:
                self.quoted((100 * m["overshoot"], 15.7, 0.05))
        self.quoted(
            (rise[4.0607] / rise[k], 3, 0.5), (2 * np.pi / np.sqrt(10), 2.0, 0.05)
        )

    def test_shifted_axis(self):
        shift = np.poly1d([1, 7, 10, 0])(np.poly1d([1, -0.5]))
        np.testing.assert_allclose(shift.coeffs, [1, 5.5, 3.75, -3.375])
        self.quoted((5.5 * 3.75 + 3.375, 24.0, 0.05))
        self.quoted(
            (rl.closed_loop_poles(24.0).real.max(), -0.5, 1e-9),
            (rl.closed_loop_poles(3.375).real.max(), -0.5, 1e-9),
        )

    def test_cancelled_pole(self):
        t = np.linspace(0, 9, 9001)
        deviation = rl.cancelled_pole_response(t) - rl.cancelled_pole_response(t, 0.0)
        self.quoted(
            (deviation[6000], 0.27, 0.005),
            (deviation[9000], 5.4, 0.05),
            (deviation[9000] / deviation[6000], 20, 0.5),
        )
        self.quoted((rl.cancelled_pole_response(t, 0.0)[-1], 0.5, 1e-3))

    def test_exercises(self):
        roots = np.roots([1, 2, 3, 4, 5])
        right = roots[roots.real > 0]
        self.assertEqual(right.size, 2)
        self.quoted((right[0].real, 0.29, 0.005), (abs(right[0].imag), 1.42, 0.005))
        self.assertEqual(rl.sign_changes(rl.routh_array([1, 2, 3, 4, 5])[:, 0]), 2)
        den = np.poly([-1, -2, -3])
        self.quoted(
            (rl.routh_critical_gain((1.0,), den), 60, 1e-6),
            (np.sqrt(11), 3.32, 0.005),
            (2 * np.pi / np.sqrt(11), 1.89, 0.005),
        )
        lagged = np.polymul([0.05, 1], [1, 7, 10, 0])
        np.testing.assert_allclose(lagged, [0.05, 1.35, 7.5, 10, 0])
        self.quoted(
            (rl.routh_critical_gain((1.0,), lagged), 52.8, 0.05),
            ((1.35 * 7.5 - 0.5) / 1.35, 7.130, 5e-4),
        )
        self.quoted((1 - 52.8 / 70, 0.25, 0.01))


if __name__ == "__main__":
    unittest.main()
