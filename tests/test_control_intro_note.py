"""Every number quoted in notes/applied_mechanics/control_systems/intro.md."""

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


car = load("plots/control_block_diagram")
so = load("algorithms/control_second_order_response")


class ControlIntroNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_fixed_pedal(self):
        b, d = car.linear_damping(), car.hill_force()
        self.quoted(
            (0.5 * 1.2 * 0.66 * 25**2, 247.5, 0.01),
            (b, 19.8, 0.01),
            (-d, 235, 0.5),
            (247.5 + d, 12, 0.5),
            (car.terminal_speed(), 5.5, 0.05),
            (-d / b, 11.9, 0.05),
            (25 - car.terminal_speed(), 19.5, 0.05),
            (1200 / b, 61, 0.5),
        )
        t, v, _ = car.simulate_car(t_end=2500.0)
        self.quoted((v[-1], 5.5, 0.1))

    def test_controllers(self):
        b, d = car.linear_damping(), -car.hill_force()
        _, v, force = car.simulate_car(kp=600.0, t_end=60.0)
        self.quoted(
            (25 - v[-1], 0.38, 0.005),
            (force[-1], 228, 0.5),
            (1200 / (b + 600), 1.9, 0.05),
            ((b + 600) / b, 31, 0.5),
            (d / 0.1, 2354, 1),
            (d / 0.1 - b, 2335, 1),
            (2335 * 1.0 / 1000, 2.3, 0.05),
        )
        _, v, _ = car.simulate_car(*car.PI_GAINS, t_end=60.0)
        self.quoted((25 - v.min(), 0.17, 0.005), (25 - v[-1], 0.0, 1e-6))
        self.quoted((car.PI_GAINS[0] / 1898, 0.5, 0.01))

    def test_late_engine(self):
        k, w = car.critical_gain()
        self.quoted((k, 1898, 0.5), (w, 1.581, 5e-4), (2 * np.pi / w, 4.0, 0.05))
        self.quoted((np.tan(1.5812), -96, 1.0), (1200 * w / 19.8, 96, 0.5))
        late = {}
        for gain in (600.0, 1500.0, 2100.0):
            t, v, _ = car.simulate_car(kp=gain, delay=1.0, t_end=40.0)
            dip = np.abs(v - v[t > 30].mean())
            late[gain] = dip[t > 30].max() / dip[(t > 5) & (t < 15)].max()
        self.assertLess(late[1500.0], 0.5)
        self.assertGreater(late[2100.0], 1.5)

    def test_fastest_damping_ratio(self):
        zetas = np.arange(0.70, 1.0, 0.01)
        settling = [
            so.step_metrics(*so.step_response(z))["settling_time"] for z in zetas
        ]
        self.quoted((zetas[np.argmin(settling)], 0.78, 0.011))

    def test_exercises(self):
        self.quoted(
            (10 / 11, 0.909, 5e-4),
            (8 / 9, 0.889, 5e-4),
            (1 - (8 / 9) / (10 / 11), 0.022, 5e-4),
            (-car.hill_force(0.03), 353, 0.5),
            (353.16 / 619.8, 0.57, 0.005),
            (600 * 353.16 / 619.8, 342, 0.5),
            (342 - 247.5, 94, 0.6),
            (so.zeta_from_overshoot(0.1), 0.591, 5e-4),
            (2 / 0.591, 3.38, 0.005),
            (np.pi**2, 9.870, 5e-4),
            (np.log(0.1) ** 2, 5.302, 5e-4),
        )


if __name__ == "__main__":
    unittest.main()
