"""Every number quoted in notes/applied_mechanics/control_systems/frequency_response.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


bode = load("algorithms/control_bode_nyquist")
so = load("algorithms/control_second_order_response")


class ControlFrequencyResponseNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_two_sines(self):
        for omega, size, angle in ((0.2, 2.3, 129), (0.8, 0.31, 216)):
            self.quoted(
                (
                    abs(bode.loop_response(omega, 1.0)),
                    size,
                    0.05 if size > 1 else 0.005,
                ),
                (-bode.phase_deg(omega, 1.0), angle, 0.5),
            )

    def test_margins(self):
        short, late = bode.bode_margins(0.0), bode.bode_margins(1.0)
        self.quoted(
            (abs(bode.loop_response(1.0)), 0.2, 1e-9),
            (short["w_gc"], 0.388, 5e-4),
            (short["pm"], 41, 0.5),
            (short["gm"], 5.0, 0.005),
            (20 * np.log10(short["gm"]), 14, 0.05),
            (short["delay_margin"], 1.86, 0.006),
            (np.radians(short["pm"]), 0.720, 5e-4),
            (late["w_gc"], 0.388, 5e-4),
            (late["pm"], 19, 0.5),
            (late["gm"], 1.53, 0.005),
            (20 * np.log10(late["gm"]), 3.7, 0.05),
            (late["delay_margin"], 0.86, 0.006),
            (np.degrees(short["w_gc"]), 22, 0.5),
            (np.degrees(10 * short["w_gc"]), 222, 0.5),
        )

    def test_nyquist(self):
        self.quoted(
            (bode.nyquist_real_axis_crossing(0.0)[1], -0.20, 0.005),
            (bode.nyquist_real_axis_crossing(1.0)[1], -0.65, 0.005),
        )
        for delay in (0.0, 1.0):
            gain = 1.2 * bode.bode_margins(delay)["gm"] * bode.loop_gain()
            self.assertEqual(bode.clockwise_encirclements(delay), 0)
            self.assertEqual(bode.clockwise_encirclements(delay, gain), 2)

    def test_sensitivity_and_step(self):
        for delay, peak, near, over in ((0.0, 1.85, 0.54, 29), (1.0, 4.13, 0.24, 65)):
            ms = bode.sensitivities(bode.OMEGA, delay)[0].max()
            _, level = bode.simulate_step(delay)
            self.quoted(
                (ms, peak, 0.006),
                (1 / ms, near, 0.005),
                (100 * (level.max() - 1), over, 0.5),
            )
        self.quoted(
            (100 * so.overshoot_formula(0.41), 24, 0.5),
            (100 * so.overshoot_formula(0.19), 54, 0.6),
        )

    def test_rise_time_rule(self):
        for zeta in (0.3, 0.7):
            crossover = 2 * np.sqrt(np.sqrt(1 + 4 * zeta**4) - 2 * zeta**2)
            product = so.step_metrics(*so.step_response(zeta))["rise_time"] * crossover
            self.assertGreater(product, 1.15)
            self.assertLess(product, 1.45)

    def test_waterbed(self):
        omega = np.logspace(-6, 5, 400001)
        log_s = np.log(bode.sensitivities(omega, 0.0)[0])
        self.quoted((np.trapezoid(log_s, omega), 0.0, 2e-3))
        self.quoted((np.pi / 4, 0.8, 0.02))

    def test_exercises(self):
        w = np.sqrt((-1 + np.sqrt(401)) / 2)
        self.quoted(
            (w**2, 9.51, 0.005),
            (w, 3.08, 0.005),
            (90 - np.degrees(np.arctan(w)), 18.0, 0.05),
            (100 * so.overshoot_formula(0.18), 56, 0.5),
        )
        self.quoted((100 * so.overshoot_formula(1 / (2 * np.sqrt(10))), 60, 0.5))
        self.quoted((10 / (np.sqrt(10) * np.sqrt(11) * np.sqrt(1.1)), 0.909, 5e-4))
        w, pm = bode.servo_margin([10.0], np.polymul([1, 1, 0], [0.1, 1]))
        self.quoted(
            (w, 3.01, 0.005),
            (np.degrees(np.arctan(w)), 71.6, 0.05),
            (np.degrees(np.arctan(0.1 * w)), 16.8, 0.05),
            (pm, 1.6, 0.05),
            (np.radians(pm) / w, 0.009, 5e-4),
        )
        w = brentq(lambda x: bode.phase_deg(x, 1.0) + 135, 0.01, 1)
        k = 0.5 / abs(bode.loop_response(w, 1.0))
        self.quoted(
            (w, 0.233, 5e-4),
            (k, 0.259, 5e-4),
            (k / 0.05, 5.2, 0.05),
            (bode.bode_margins(1.0, k)["gm"], 2.96, 0.006),
            (0.388 / w, 1.7, 0.05),
        )
        self.quoted((2 / 340 * 1000, 5.88, 0.005), (850 / 170, 5, 1e-9))


if __name__ == "__main__":
    unittest.main()
