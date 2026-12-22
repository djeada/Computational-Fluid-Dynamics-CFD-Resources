"""Every number quoted in notes/applied_mechanics/control_systems/system_modeling.md."""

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


so = load("algorithms/control_second_order_response")


class ControlSystemModelingNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_tank(self):
        self.quoted(
            (so.tank_resistance(), 200, 1e-9),
            (so.tank_resistance(0.25, 0.005), 100, 1e-9),
        )
        t = np.array([0.0, 200.0, 5000.0])
        exact, linear = so.tank_step(0.001, t)
        self.quoted(
            (linear[1], 1.126, 5e-4), (linear[2], 1.2, 1e-3), (exact[2], 1.21, 1e-3)
        )
        exact, linear = so.tank_step(-0.005, t)
        self.quoted((linear[2], 0.0, 1e-3), (exact[2], 0.25, 1e-3))
        self.quoted(
            *((1 - np.exp(-n), q, 0.005) for n, q in ((1, 0.63), (3, 0.95), (4, 0.98)))
        )

    def test_heater_and_motor(self):
        self.quoted(
            (0.12 * 4180, 502, 0.5),
            (1000 / 501.6, 2, 0.01),
            (5000 / 501.6, 10, 0.05),
            (5000 / 4180, 1.2, 0.01),
        )
        # R_a = 2, L_a = 0.5, K = 0.1, J = 0.01, b = 0.1
        bracket = np.polyadd(np.polymul([0.5, 2], [0.01, 0.1]), [0.1**2])
        np.testing.assert_allclose(bracket / bracket[0], [1, 14, 42])
        self.quoted((0.1 / bracket[0], 20, 1e-9))
        slow, fast = np.sort(np.roots(bracket))[::-1]
        self.quoted((slow, -4.35, 0.005), (fast, -9.65, 0.005))

    def test_second_order_table(self):
        table = (
            (0.1, 0.55, 1.58, 72.9, 19.2, 20.0),
            (0.3, 0.66, 1.65, 37.2, 5.62, 6.67),
            (0.5, 0.82, 1.81, 16.3, 4.04, 4.00),
            (0.7, 1.06, 2.20, 4.6, 2.99, 2.86),
        )
        for zeta, rise, peak, over, settle, rule in table:
            m = so.step_metrics(*so.step_response(zeta))
            self.quoted(
                (m["rise_time"], rise, 0.005),
                (m["peak_time"], peak, 0.005),
                (100 * m["overshoot"], over, 0.05),
                (m["settling_time"], settle, 0.05 if zeta == 0.1 else 0.005),
                (so.settling_time_estimate(zeta), rule, 0.005),
            )

    def test_step_formula(self):
        t, y = so.step_response(0.3)
        wd = 2 * np.sqrt(1 - 0.09)
        formula = 1 - np.exp(-0.6 * t) / np.sqrt(0.91) * np.sin(wd * t + np.arccos(0.3))
        np.testing.assert_allclose(y, formula, atol=1e-6)

    def test_settling_rule_at_its_worst(self):
        m = so.step_metrics(*so.step_response(0.78, omega_n=1.0))
        self.quoted(
            (m["settling_time"], 3.6, 0.05),
            (4 / 0.78, 5.1, 0.05),
            (4 / 0.78 / m["settling_time"], 1.42, 0.01),
        )

    def test_specification_not_reached(self):
        """The old metrics raised an IndexError or reported t = 0 here."""
        t = np.linspace(0, 1, 101)
        m = so.step_metrics(t, 0.5 * t)
        self.assertTrue(np.isnan(m["settling_time"]))
        self.assertTrue(np.isnan(m["rise_time"]))

    def test_broomstick(self):
        pole = np.sqrt(1.2 * 9.81 / (1.0 * 0.5))
        self.quoted((pole, 4.85, 0.005), (1 / pole, 0.21, 0.005))

    def test_exercises(self):
        self.quoted(
            (1.2**2, 1.44, 1e-9),
            (1 + 200 * 0.002, 1.40, 1e-9),
            (1.1**2 - 1.2, 0.01, 1e-9),
        )
        self.quoted(
            (np.sqrt(2 / 0.02), 10, 1e-9),
            (0.1 / 0.02 / 20, 0.25, 1e-9),
            (so.overshoot_formula(0.25), 0.44, 0.005),
        )
        self.quoted((np.sqrt(1 - 0.25**2), 0.968, 5e-4), (-0.21 / 0.02, -10.5, 1e-9))
        self.quoted(
            (np.sqrt(9.81 / 0.5), 4.43, 0.005), (2 * np.pi / 4.429, 1.42, 0.005)
        )
        self.quoted((1 / (2 * np.sqrt(4)), 0.25, 1e-12))


if __name__ == "__main__":
    unittest.main()
