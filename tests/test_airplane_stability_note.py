"""Check the numbers in the note on airplane stability and control."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_stability", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


modes = load("algorithms/airplane_longitudinal_modes")

MODEL = modes.wing_tail()
MARGIN = 0.89 / 4.6


class StaticTest(unittest.TestCase):
    def test_neutral_point(self):
        self.assertAlmostEqual(MODEL["downwash"], 0.350, delta=5e-4)
        self.assertAlmostEqual(MODEL["a_tail"], 0.491, delta=5e-4)
        self.assertAlmostEqual(MODEL["a_total"], 4.60, delta=0.005)
        self.assertAlmostEqual(MODEL["h_n"], 0.53, delta=0.005)
        self.assertAlmostEqual(MODEL["h_n"] - 0.20, 0.33, delta=0.005)
        self.assertAlmostEqual(MODEL["h_n"] - 0.336, 0.193, delta=0.001)
        self.assertAlmostEqual(MARGIN, 0.193, delta=0.001)
        self.assertAlmostEqual(MARGIN * 1.49, 0.29, delta=0.003)
        # The model agrees with the coefficients used for the dynamics.
        self.assertAlmostEqual(MODEL["a_total"], modes.AIRCRAFT["cl_alpha"], places=2)

    def test_gust(self):
        h = MODEL["h_n"] - MARGIN
        gust = np.radians(2)
        wing, tail, m_wing, m_tail = modes.gust_moments(gust, h)
        self.assertAlmostEqual(wing, 4306, delta=1)
        self.assertAlmostEqual(tail, 514, delta=1)
        self.assertAlmostEqual(m_wing, 872, delta=1)
        self.assertAlmostEqual(m_tail, -2262, delta=1)
        self.assertAlmostEqual(m_wing / wing, 0.20, delta=0.005)
        self.assertAlmostEqual(-m_tail / tail, 4.40, delta=0.005)
        self.assertAlmostEqual(m_wing + m_tail, -1390, delta=1)
        total = -0.89 * gust * 1852.8 * 16.2 * 1.49
        self.assertAlmostEqual(total, m_wing + m_tail, delta=1)

    def test_no_moment_at_the_neutral_point(self):
        *_, m_wing, m_tail = modes.gust_moments(0.03, MODEL["h_n"])
        self.assertAlmostEqual(m_wing + m_tail, 0, places=8)

    def test_trim(self):
        for cl, angle in ((0.36, -0.5), (1.2, -8.2)):
            delta, _ = modes.elevator_to_trim(cl)
            self.assertAlmostEqual(np.degrees(delta), angle, delta=0.05)
        forward = dict(modes.AIRCRAFT, cm_alpha=-4.6 * (MARGIN + 0.10))
        delta, alpha = modes.elevator_to_trim(1.2, forward)
        self.assertAlmostEqual(np.degrees(delta), -14.5, delta=0.05)
        self.assertAlmostEqual(4.6 * alpha + 0.43 * delta, 1.2)
        setting = (-0.05 - 0.06) / (0.9 * MODEL["tail_volume"] * 4.0)
        self.assertAlmostEqual(np.degrees(setting), -3, delta=0.35)


class DynamicTest(unittest.TestCase):
    def setUp(self):
        self.d = modes.trim_and_derivatives()
        a, _ = modes.state_space(self.d)
        self.short, self.phugoid = modes.split_modes(np.linalg.eigvals(a))

    def test_short_period(self):
        d = self.d
        self.assertAlmostEqual(self.short.real, -4.07, delta=0.005)
        self.assertAlmostEqual(self.short.imag, 3.83, delta=0.006)
        self.assertAlmostEqual(-d["Mq"], 4.12, delta=0.005)
        self.assertAlmostEqual(-55 * d["Mwdot"], 1.73, delta=0.005)
        self.assertAlmostEqual(-d["Zw"], 2.30, delta=0.005)
        self.assertAlmostEqual(-55 * d["Mw"], 21.8, delta=0.05)
        self.assertAlmostEqual(d["Zw"] * d["Mq"], 9.5, delta=0.05)
        wn, zeta = modes.short_period_approximation(d)
        self.assertAlmostEqual(wn, 5.6, delta=0.01)
        self.assertAlmostEqual(zeta, 0.73, delta=0.003)
        self.assertAlmostEqual(np.log(2) / 4.07, 0.17, delta=0.001)

    def test_phugoid(self):
        self.assertAlmostEqual(self.phugoid.real, -0.015, delta=5e-4)
        self.assertAlmostEqual(self.phugoid.imag, 0.210, delta=5e-4)
        self.assertAlmostEqual(2 * np.pi / self.phugoid.imag, 29.9, delta=0.05)
        factor = np.sqrt(2) * np.pi / 9.81
        self.assertAlmostEqual(factor, 0.453, delta=5e-4)
        self.assertAlmostEqual(factor * 55, 24.9, delta=0.05)
        self.assertAlmostEqual(factor * 230, 104, delta=0.5)
        zeta = -self.phugoid.real / abs(self.phugoid)
        self.assertAlmostEqual(zeta, 0.07, delta=0.002)

    def test_margin_sweep(self):
        for margin, time in ((-0.05, 3.2), (-0.10, 1.4)):
            growth = modes.margin_sweep([margin])[0].real.max()
            self.assertAlmostEqual(np.log(2) / growth, time, delta=0.04)
        for margin, oscillates in ((0.07, True), (0.06, False)):
            fastest = min(modes.margin_sweep([margin])[0], key=lambda e: e.real)
            self.assertEqual(abs(fastest.imag) > 0.1, oscillates)
        self.assertAlmostEqual(modes.margin_sweep([0.0])[0].real.max(), 0, places=6)


class LateralTest(unittest.TestCase):
    def test_modes(self):
        roll, spiral, dutch = modes.lateral_modes(modes.lateral_matrix())
        self.assertAlmostEqual(-1 / roll, 0.1, delta=0.02)
        self.assertAlmostEqual(np.log(2) / -spiral, 53, delta=0.5)
        self.assertAlmostEqual(2 * np.pi / dutch.imag, 2.1, delta=0.04)
        self.assertAlmostEqual(-dutch.real / abs(dutch), 0.22, delta=0.005)
        self.assertAlmostEqual(np.degrees(np.radians(5) ** 2), 0.4, delta=0.04)

    def test_bank_left_over(self):
        values, vectors = np.linalg.eig(modes.lateral_matrix())
        start = np.linalg.solve(vectors, np.radians([5.0, 0, 0, 0]).astype(complex))
        state = (vectors * np.exp(values * 8)) @ start
        self.assertAlmostEqual(np.degrees(state[3].real), -0.3, delta=0.02)

    def test_dihedral_trade(self):
        found = [
            modes.lateral_modes(
                modes.lateral_matrix(lat=dict(modes.LATERAL, cl_beta=-e))
            )
            for e in (0.0, 0.2)
        ]
        self.assertAlmostEqual(np.log(2) / found[0][1], 20, delta=0.6)
        self.assertLess(found[1][1], 0)
        zeta = [-f[2].real / abs(f[2]) for f in found]
        self.assertGreater(zeta[0], zeta[1])


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        tail = 0.9 * 3.6 / 16 * 4.3 * 0.65
        self.assertAlmostEqual(tail, 0.566, delta=5e-4)
        h_n = 0.22 + tail / (4.4 + tail) * 3
        self.assertAlmostEqual(h_n, 0.562, delta=5e-4)
        self.assertAlmostEqual((h_n - 0.05) * 1.5, 0.77, delta=0.003)
        self.assertAlmostEqual(0.17 / 1.5, 0.113, delta=5e-4)
        self.assertAlmostEqual(5.2 * 0.17 / 1.5, 0.59, delta=0.001)
        self.assertAlmostEqual(80 * 1.5 / 1200, 0.10)
        self.assertAlmostEqual(0.07 / 1.5, 0.047, delta=5e-4)
        delta = -(0.06 - np.radians(5)) / -1.31
        self.assertAlmostEqual(delta, -0.0208, delta=5e-5)
        self.assertAlmostEqual(np.degrees(delta), -1.2, delta=0.01)
        self.assertAlmostEqual(0.453 * 60, 27, delta=0.2)
        self.assertAlmostEqual((65**2 - 55**2) / 19.62, 61, delta=0.2)


if __name__ == "__main__":
    unittest.main()
