"""Every number quoted in notes/applied_mechanics/control_systems/feedback_control.md."""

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


bode = load("algorithms/control_bode_nyquist")
rl = load("algorithms/control_root_locus")
so = load("algorithms/control_second_order_response")


class ControlFeedbackNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_amplifier(self):
        self.quoted(
            (bode.closed_loop_gain(1e4, 0.01), 99.0, 0.05),
            (bode.closed_loop_gain(5e3, 0.01), 98.0, 0.05),
        )

    def test_draw_off(self):
        self.quoted((0.005 / 0.5, 0.010, 1e-9))
        _, level, flow = bode.simulate_draw_off()
        self.quoted((-1e3 * level[-1], 10, 0.05), (1e3 * flow[-1], 5, 0.05))
        _, level, flow = bode.simulate_draw_off(20.0)
        self.quoted((1e3 * level[-1], 0, 0.05), (1e3 * flow[-1], 5, 0.05))

    def test_ramp(self):
        self.quoted(
            (50 / 5, 10, 1e-9),
            (3 / 10, 0.3, 1e-9),
            (4 * 10 / 2, 20, 1e-9),
            (1 / 20, 0.05, 1e-9),
        )

    def test_servo_designs(self):
        alpha, time, *lead = bode.lead_design()
        beta, lag_time, *lag = bode.lag_design()
        self.quoted(
            (alpha, 0.227, 1.5e-3),
            (np.sqrt(alpha), 0.477, 1e-3),
            (time, 0.232, 5e-4),
            (1 / (9.05 * 0.477), 0.232, 5e-4),
        )
        self.quoted(
            (beta, 9.1, 0.05),
            (lag_time, 6.0, 0.05),
            (2 * np.tan(np.radians(40)), 1.68, 0.005),
            (10 / alpha, 44, 0.5),
        )
        plain = ([40.0], [1.0, 2.0, 0.0])
        t = np.linspace(0, 25, 50001)
        for loop, w, pm, over, settle, tol in (
            (plain, 6.17, 18, 60, 3.7, 0.05),
            (lead, 9.05, 51.5, 21, 0.62, 0.005),
            (lag, 1.68, 45, 27, 7.1, 0.05),
        ):
            m = so.step_metrics(t, bode.servo_step(*loop, t))
            crossover, margin = bode.servo_margin(*loop)
            self.quoted(
                (crossover, w, 0.005),
                (margin, pm, 0.5),
                (100 * m["overshoot"], over, 0.5),
                (m["settling_time"], settle, tol),
            )

    def test_exercises(self):
        self.quoted(
            (2000 / 41, 48.8, 0.05),
            (8000 / 161, 49.7, 0.05),
            (100 * (1 - (2000 / 41) / (8000 / 161)), 1.9, 0.1),
        )
        self.quoted(
            (20000 / 205, 97.56, 0.005),
            (100 * (1 - 1 / 1.02), 2, 0.05),
            (100 / 205, 0.5, 0.05),
        )
        roots = np.roots([1, 7, 10, 20])
        pair = roots[roots.imag > 0][0]
        self.quoted(
            (pair.real, -0.56, 0.005),
            (pair.imag, 1.76, 0.005),
            (-pair.real / abs(pair), 0.30, 0.005),
            (70 / 20, 3.5, 1e-9),
        )
        self.quoted(
            (np.degrees(np.arcsin(0.9 / 1.1)), 54.9, 0.05),
            (1 / (0.5 * np.sqrt(0.1)), 6.32, 0.005),
            (np.sqrt(10), 3.16, 0.005),
        )
        a, b = np.degrees(np.arctan([10, 91]))
        self.quoted((a, 84.3, 0.05), (b, 89.4, 0.05), (a - b, -5.1, 0.05))
        self.assertLess(90 - np.degrees(np.arctan(10)), 6)


if __name__ == "__main__":
    unittest.main()
