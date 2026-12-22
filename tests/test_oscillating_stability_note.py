"""Check the numbers in the note on stability of oscillating systems."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_pecking", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


modes = load("algorithms/airplane_longitudinal_modes")
cases = load("plots/airplane_stability_classification")


class OscillatorTest(unittest.TestCase):
    def test_five_cases(self):
        growth = [cases.eigenvalues(c, k).real.max() for _, c, k in cases.CASES]
        self.assertLess(max(growth[:2]), 0)
        self.assertAlmostEqual(growth[2], 0)
        self.assertGreater(min(growth[3:]), 0)

    def test_envelope_bounds_the_response(self):
        t = np.linspace(0, 12, 4001)
        for _, c, k in cases.CASES[1:4]:
            lam = cases.eigenvalues(c, k)
            amplitude = np.sqrt(k) / abs(lam[0].imag)
            envelope = amplitude * np.exp(lam.real.max() * t)
            x = cases.free_response(c, k, t)
            self.assertLessEqual((np.abs(x) - envelope).max(), 1e-9)
            self.assertAlmostEqual((np.abs(x) / envelope).max(), 1, places=3)

    def test_decrement(self):
        delta = np.log(10 / 5.3)
        self.assertAlmostEqual(delta, 0.635, delta=5e-4)
        self.assertAlmostEqual(np.log(5.3 / 2.8), delta, delta=0.005)
        self.assertAlmostEqual(delta / (2 * np.pi), 0.10, delta=0.002)
        self.assertAlmostEqual(delta / 2, 0.32, delta=0.003)
        self.assertAlmostEqual(np.log(2) / (delta / 2), 2.2, delta=0.02)


class PilotTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.a, cls.b = modes.state_space(modes.trim_and_derivatives())

    def test_airplane(self):
        wn, zeta = modes.short_period_approximation(modes.trim_and_derivatives())
        self.assertAlmostEqual(wn, 5.59, delta=0.005)
        self.assertAlmostEqual(wn**2, 31.3, delta=0.05)
        self.assertAlmostEqual(2 * zeta * wn, 8.14, delta=0.005)
        growth = modes.margin_sweep([-0.10 / 4.6])[0].real.max()
        self.assertAlmostEqual(0.10 / 4.6, 0.022, delta=5e-4)
        self.assertAlmostEqual(growth, 0.11, delta=0.002)
        self.assertAlmostEqual(np.log(2) / growth, 6, delta=0.3)

    def test_critical_gain(self):
        gain, omega = modes.critical_pilot_gain(self.a, self.b, 0.3)
        self.assertAlmostEqual(gain, 1.14, delta=0.005)
        self.assertAlmostEqual(omega, 4.62, delta=0.005)
        self.assertAlmostEqual(2 * np.pi / omega, 1.36, delta=0.002)
        self.assertAlmostEqual(np.degrees(omega * 0.3), 79, delta=0.6)
        self.assertAlmostEqual(omega * 0.3, 1.39, delta=0.004)
        gain, omega = modes.critical_pilot_gain(self.a, self.b, 0.5)
        self.assertAlmostEqual(gain, 0.90, delta=0.005)
        self.assertAlmostEqual(omega, 3.28, delta=0.005)

    def test_three_pilots(self):
        gain, _ = modes.critical_pilot_gain(self.a, self.b)
        t = np.linspace(0, 10, 2001)
        pitch = {}
        for factor in (0.5, 1.0, 1.1):
            x, _ = modes.simulate_pilot_loop(self.a, self.b, factor * gain, t)
            pitch[factor] = np.degrees(x[:, 3])
        self.assertAlmostEqual(0.5 * gain, 0.57, delta=0.005)
        self.assertLess(t[np.argmax(pitch[0.5] > 1.9)], 1.0)
        early, late = (t > 4) & (t < 6), t > 8
        steady = pitch[1.0]
        self.assertAlmostEqual(np.ptp(steady[early]), np.ptp(steady[late]), delta=0.12)
        self.assertAlmostEqual(pitch[1.1][t < 1].max(), 4, delta=0.3)
        self.assertAlmostEqual(pitch[1.1].max(), 11, delta=0.4)


class RateLimitTest(unittest.TestCase):
    t = np.linspace(0, 4, 4001)

    def test_unstable_airframe(self):
        ac = dict(modes.AIRCRAFT, cm_alpha=modes.UNSTABLE_CM_ALPHA)
        a, _ = modes.state_space(modes.trim_and_derivatives(ac))
        growth = np.linalg.eigvals(a).real.max()
        self.assertAlmostEqual(np.log(2) / growth, 0.50, delta=0.005)
        self.assertAlmostEqual(0.9 / 4.6, 0.20, delta=0.005)
        self.assertAlmostEqual(np.degrees(modes.RATE_LIMIT), 10)

    def test_small_and_large_gust(self):
        small, _ = modes.simulate_augmented(np.radians(4), self.t)
        self.assertLess(np.degrees(np.abs(small[self.t > 1.2]).max()), 0.2)
        large, delta = modes.simulate_augmented(np.radians(9), self.t)
        early = self.t < 2.9
        self.assertAlmostEqual(np.degrees(large[early].min()), -13, delta=0.3)
        self.assertGreater(np.degrees(large.max()), 25)
        rate = np.abs(np.diff(delta)) / self.t[1]
        self.assertLessEqual(rate.max(), modes.RATE_LIMIT * (1 + 1e-9))
        gain = (-0.89 - 0.9) / -1.28
        self.assertAlmostEqual(gain * 9, 12.6, delta=0.05)
        self.assertAlmostEqual(gain * 9 / 10, 1.3, delta=0.05)

    def test_without_limit_it_is_the_stable_airplane(self):
        alpha, _ = modes.simulate_augmented(np.radians(9), self.t, rate_limit=np.inf)
        self.assertLess(np.degrees(np.abs(alpha[self.t > 1.5]).max()), 0.2)


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        zeta = 8 / (2 * np.sqrt(1600))
        self.assertAlmostEqual(zeta, 0.10)
        self.assertAlmostEqual(20 * np.sqrt(1 - zeta**2), 19.9, delta=0.005)
        delta = 2 * np.pi * zeta / np.sqrt(1 - zeta**2)
        self.assertAlmostEqual(delta, 0.631, delta=5e-4)
        self.assertAlmostEqual(np.log(2) / delta, 1.1, delta=0.005)
        roots = np.sort(np.roots([2, 160, 800]))
        np.testing.assert_allclose(roots, [-74.6, -5.36], atol=0.05)
        self.assertAlmostEqual(np.log(2) / 0.25, 2.8, delta=0.03)
        self.assertAlmostEqual(np.log(2) / 0.25 * 20 / (2 * np.pi), 9, delta=0.3)
        self.assertAlmostEqual(np.log(2) / 2, 0.35, delta=0.004)
        slow = -5 + np.sqrt(29)
        self.assertAlmostEqual(slow, 0.385, delta=5e-4)
        self.assertAlmostEqual(np.log(2) / slow, 1.8, delta=0.01)


if __name__ == "__main__":
    unittest.main()
