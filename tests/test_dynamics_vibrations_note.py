"""Numbers quoted in the note on mechanical vibrations."""

import importlib.util
import unittest
from math import hypot, log, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.special import ellipk

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]
G = 9.81


def load(path):
    spec = importlib.util.spec_from_file_location(
        path.replace("/", "_"), ROOT / "scripts" / path / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sdof = load("algorithms/dynamics_sdof_response")
two = load("algorithms/dynamics_two_dof_modes")


class Near(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")


class ScriptTests(Near):
    def test_period_error_of_newmark(self):
        for steps, (t, x) in sdof.coarse_step_study((10, 20)).items():
            ratio = sdof.newmark_period_ratio(steps)
            self.near(x, np.cos(2 * pi * t / ratio), 1e-9)
            self.near(ratio - 1, (2 * pi / steps) ** 2 / 12, 1.2e-3)


class NoteTests(Near):
    def test_simple_numbers(self):
        self.near([sqrt(900 / 4), 15 / 2 / pi], [15, 2.39], 5e-3)
        w = sqrt(G / 0.005)
        self.near([w, w / 2 / pi], [44.3, 7.05], [0.05, 5e-3])
        self.near(2 / pi * ellipk(0.5), 1.18, 5e-3)

    def test_decay(self):
        w = 2 * pi
        period = 1 / sqrt(1 - 0.05**2)
        peaks = 10 * sdof.free_response(period * np.arange(6), 0.05, w, 1.0, 0.0)
        self.near([peaks[1] / peaks[0], peaks[5]], [0.73, 2.1], [5e-3, 0.05])
        self.near([log(10 / 2.1) / 5, log(10 / 2.1) / 10 / pi], [0.312, 0.050], 5e-4)
        delta = log(4) / 4
        self.near([delta, delta / hypot(2 * pi, delta)], [0.347, 0.055], 5e-4)

    def test_forced(self):
        self.near(sdof.magnification(1.0, 0.05), 10, 1e-9)
        self.near(25 * sdof.magnification(0.9, 0.1), 95.5, 0.05)
        shift = 0.5 * 0.25 / 70 * 1e3
        self.near([shift, shift * sdof.magnification(1.0, 0.1)], [1.8, 8.9], 0.05)
        r = np.linspace(0.1, 3, 3001)
        self.near(np.max(r**2 * sdof.magnification(r, 0.1)), 5, 0.05)

    def test_isolation(self):
        omega = 40 * pi
        r = sqrt(1 + 1 / 0.15)
        natural = omega / r
        self.near(
            [omega, r**2, r, natural],
            [125.7, 7.67, 2.77, 45.4],
            [0.05, 5e-3, 5e-3, 0.05],
        )
        self.near([0.2 * natural**2, 1e3 * G / natural**2], [412, 4.8], [0.5, 0.05])
        self.near(sdof.transmissibility(r, 0.0), 0.15, 1e-9)
        rubber = sdof.transmissibility(r, 0.1)
        self.near([rubber, 500 * rubber], [0.171, 85], [5e-4, 0.5])
        self.near(sdof.transmissibility(1.0, 0.1), 5.1, 0.05)

    def test_modes_by_hand(self):
        w, modes = two.normal_modes(
            10 * np.eye(2), np.array([[2e3, -1e3], [-1e3, 2e3]])
        )
        self.near(w, [10, 17.3], 0.05)
        self.near(modes[1] / modes[0], [1, -1], 1e-9)

    def test_mass_damper(self):
        cases = two.absorber_cases()
        m, k, _ = two.matrices(two.M1, two.M2, two.K1, cases[0][1])
        w, modes = two.normal_modes(m, k)
        self.near(w / 2 / pi, [1.79, 2.24], 5e-3)
        self.near(modes[1] / modes[0], [5, -4], 1e-6)
        omega = 2 * pi * np.linspace(1, 3, 4001)
        quoted = ((56, None), (5.9, 20))
        for (_, k2, c2), (peak, stroke) in zip(cases, quoted):
            m, k, c = two.matrices(two.M1, two.M2, two.K1, k2, two.C1, c2)
            x = two.receptance(omega, m, k, c, np.array([two.K1, 0.0]))
            self.near(np.abs(x[:, 0]).max(), peak, 0.5 if stroke is None else 0.05)
            if stroke:
                self.near(np.abs(x[:, 1] - x[:, 0]).max(), stroke, 0.5)
        self.near(two.den_hartog_tuning(0.05), [0.952, 0.127], 5e-4)
        self.near([cases[0][1], 1e6 / cases[0][1]], [7896, 127], 0.5)

    def test_time_step(self):
        extra = [100 * (sdof.newmark_period_ratio(n) - 1) for n in (10, 20, 50)]
        self.near(extra, [3.2, 0.8, 0.13], [0.05, 0.05, 5e-3])

    def test_exercises(self):
        w = 2 * pi * 1.9
        k = 40e3 * w**2
        self.near([w, k / 1e6, 280e3 / k], [11.94, 5.70, 0.049], [5e-3, 5e-3, 5e-4])
        self.near(
            [28e6 / k, w**2 * 28e3 / k, 1 / (pi * 0.005)],
            [4.9, 0.70, 64],
            [0.05, 5e-3, 0.5],
        )
        w = sqrt(G / 0.12)
        drop = sqrt(1200 / 1500)
        self.near(
            [w, w / 2 / pi, drop, drop * w / 2 / pi], [9.04, 1.44, 0.894, 1.29], 5e-3
        )


if __name__ == "__main__":
    unittest.main()
