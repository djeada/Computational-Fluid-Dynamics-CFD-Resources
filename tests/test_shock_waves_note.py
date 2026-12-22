"""The shock and fan relations and every number quoted in the shock-wave note."""

import importlib.util
import unittest
from math import cos, exp, pi, radians, sin, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(name):
    path = ROOT / "scripts/plots" / name / "main.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


waves = load("shock_and_expansion_waves")
gas = load("gas_thermodynamics")
R, CP = 287.0, 1004.5


class RelationTests(unittest.TestCase):
    def test_jumps_conserve_mass_momentum_and_energy(self):
        for gamma in (1.2, 1.4, 5 / 3):
            for mach in (1.01, 2.0, 7.0):
                jump = waves.normal_shock(mach, gamma)
                rho, p = jump["rho"], jump["p"]
                sound = sqrt(p / rho)  # a2 / a1
                self.assertAlmostEqual(rho * jump["mach"] * sound, mach, places=9)
                ahead = 1 + gamma * mach**2
                behind = p * (1 + gamma * jump["mach"] ** 2)
                self.assertAlmostEqual(behind / ahead, 1, places=12)
                ahead = 1 + 0.5 * (gamma - 1) * mach**2
                behind = p / rho * (1 + 0.5 * (gamma - 1) * jump["mach"] ** 2)
                self.assertAlmostEqual(behind / ahead, 1, places=12)

    def test_oblique_shock_keeps_the_tangential_speed(self):
        for strong in (False, True):
            jump = waves.oblique_shock(waves.TURN, 2.0, strong)
            before = 2.0 * cos(jump["beta"])
            after = jump["mach"] * sqrt(jump["T"]) * cos(jump["beta"] - waves.TURN)
            self.assertAlmostEqual(before, after, places=9)

    def test_detached_shock_and_too_large_turn_are_refused(self):
        with self.assertRaises(ValueError):
            waves.wave_angle(radians(25), 2.0)
        with self.assertRaises(ValueError):
            waves.mach_after_expansion(2.0, radians(105))

    def test_fan_boundaries(self):
        last = waves.mach_after_expansion(2.0, waves.TURN)
        rear = np.arcsin(1 / last) - waves.TURN
        angles = np.array([pi / 6 + 0.01, rear - 0.01])
        np.testing.assert_allclose(waves.fan_mach(angles, 2.0, waves.TURN), [2.0, last])

    def test_steepening_pulse_breaks_when_characteristics_cross(self):
        x = np.linspace(0, 1, 20001)
        lead = 1.2 * waves.pulse_speed(waves.pulse(x))
        time = waves.breaking_time()
        self.assertTrue(np.all(np.diff(x + 0.99 * time * lead) > 0))
        self.assertFalse(np.all(np.diff(x + 1.01 * time * lead) > 0))
        self.assertAlmostEqual(1e3 * time, 6, delta=0.15)
        self.assertAlmostEqual(time * 340.3, 2, delta=0.05)


class NoteNumberTests(unittest.TestCase):
    def test_table(self):
        rows = """1.2 0.8422 1.513 1.342 1.128 0.9928 0.0072
        1.5 0.7011 2.458 1.862 1.320 0.9298 0.0728
        2 0.5774 4.500 2.667 1.688 0.7209 0.3273
        3 0.4752 10.333 3.857 2.679 0.3283 1.1137
        5 0.4152 29.000 5.000 5.800 0.0617 2.7852"""
        for row in rows.splitlines():
            mach, *quoted = map(float, row.split())
            jump = waves.normal_shock(mach)
            values = [jump[key] for key in ("mach", "p", "rho", "T", "p0", "s")]
            np.testing.assert_allclose(values, quoted, atol=5.1e-4, rtol=0)
            r, p = jump["rho"], jump["p"]
            self.assertAlmostEqual(r, (1 + 6 * p) / (6 + p), places=9)
        self.assertAlmostEqual(4.5 ** (1 / 1.4), 2.93, places=2)

    def test_mach_two_example(self):
        jump = waves.normal_shock(2.0)
        sound = sqrt(1.4 * R * 288.15)
        u1 = 2 * sound
        rho1 = 101325 / (R * 288.15)
        u2 = u1 / jump["rho"]
        total = 1.8 * 288.15
        for value, quoted, delta in (
            (sound, 340.3, 0.05),
            (u1, 680.5, 0.06),
            (rho1, 1.225, 5e-4),
            (total, 518.7, 0.05),
            (101.325 * waves.total_pressure(2), 792.8, 0.05),
            (101.325 * jump["p"], 456.0, 0.05),
            (288.15 * jump["T"], 486.3, 0.05),
            (rho1 * jump["rho"], 3.267, 5e-4),
            (u2, 255.2, 0.05),
            (101.325 * waves.total_pressure(2) * jump["p0"], 571.5, 0.06),
            (rho1 * u1, 834, 0.5),
            ((101325 + rho1 * u1**2) / 1e3, 668.7, 0.05),
            ((101325 * jump["p"] + rho1 * u1 * u2) / 1e3, 668.7, 0.05),
            ((CP * 288.15 + u1**2 / 2) / 1e3, 521.0, 0.05),
            (u1 * u2 / 1e5, 1.737, 5e-4),
            (sqrt(1.4 * R * total / 1.2), 416.7, 0.05),
        ):
            self.assertAlmostEqual(value, quoted, delta=delta)

    def test_expansion_shock_and_weak_shocks(self):
        jump = waves.normal_shock(0.8)
        self.assertAlmostEqual(jump["p"], 0.58, places=2)
        self.assertAlmostEqual(jump["p0"], 1.0165, places=4)
        self.assertGreater(jump["mach"], 1)

        def estimate(mach):
            return 2.8 / (3 * 2.4**2) * (mach**2 - 1) ** 3

        ratio = estimate(1.05) / waves.normal_shock(1.05)["s"]
        self.assertAlmostEqual(ratio, 1.19, places=2)
        self.assertAlmostEqual(estimate(1.2) / waves.normal_shock(1.2)["s"], 1.9, 1)
        self.assertAlmostEqual(estimate(1.001) / waves.normal_shock(1.001)["s"], 1, 2)
        self.assertAlmostEqual(1 - waves.normal_shock(1.2)["p0"], 0.007, places=3)

    def test_pitot(self):
        self.assertAlmostEqual(waves.rayleigh_pitot(2.0), 5.64, places=2)
        self.assertAlmostEqual(waves.total_pressure(2.0), 7.82, places=2)
        for m in (1.5, 3.0):  # the closed formula in the note
            first = (2.4**2 * m**2 / (5.6 * m**2 - 0.8)) ** 3.5
            closed = first * (1 - 1.4 + 2.8 * m**2) / 2.4
            self.assertAlmostEqual(closed, waves.rayleigh_pitot(m), places=9)
        mach = brentq(lambda m: waves.rayleigh_pitot(m) - 8, 1, 5)
        wrong = sqrt(5 * (8 ** (1 / 3.5) - 1))
        self.assertAlmostEqual(mach, 2.417, places=3)
        self.assertAlmostEqual(wrong, 2.014, places=3)
        self.assertAlmostEqual(1 - wrong / mach, 0.17, places=2)

    def test_maximum_turning(self):
        quoted = {1.5: 12.1, 2: 23.0, 3: 34.1, 5: 41.1, 1e5: 45.6}
        for mach, angle in quoted.items():
            limit = np.degrees(waves.maximum_turning(mach)[0])
            self.assertAlmostEqual(limit, angle, delta=0.05)

    def check(self, jump, **quoted):
        for key, (value, places) in quoted.items():
            found = np.degrees(jump[key]) if key == "beta" else jump[key]
            self.assertAlmostEqual(found, value, delta=0.51 * 10**-places, msg=key)

    def test_wedges(self):
        weak = waves.oblique_shock(waves.TURN, 2.0)
        self.check(weak, beta=(39.3, 1), normal=(1.267, 3), p=(1.707, 3), T=(1.170, 3))
        self.check(weak, p0=(0.985, 3), mach=(1.64, 2))
        behind = waves.normal_shock(weak["normal"])["mach"]
        self.assertAlmostEqual(behind, 0.803, places=3)
        self.assertAlmostEqual(1 - weak["p0"], 0.015, places=3)
        strong = waves.oblique_shock(waves.TURN, 2.0, strong=True)
        self.check(strong, beta=(83.7, 1), p=(4.44, 2), mach=(0.604, 3))
        third = waves.oblique_shock(radians(15), 3.0)
        self.check(
            third, beta=(32.24, 2), normal=(1.600, 3), p=(2.82, 2), p0=(0.895, 3)
        )
        self.check(third, mach=(2.25, 2))

    def test_inlet(self):
        first = waves.oblique_shock(radians(12), 3.0)
        second = waves.oblique_shock(radians(15), first["mach"])
        last = waves.normal_shock(second["mach"])
        self.check(first, mach=(2.41, 2), p0=(0.940, 3))
        self.check(second, mach=(1.80, 2), p0=(0.934, 3))
        self.check(last, p0=(0.814, 3))
        self.assertAlmostEqual(first["p0"] * second["p0"] * last["p0"], 0.71, 2)

    def test_expansions(self):
        quoted = {1.5: 11.91, 2: 26.38, 2.5: 39.12, 3: 49.76, np.inf: 130.45}
        for mach, angle in quoted.items():
            self.assertAlmostEqual(np.degrees(waves.prandtl_meyer(mach)), angle, 2)
        last = waves.mach_after_expansion(2.0, waves.TURN)
        self.assertAlmostEqual(last, 2.385, places=3)
        ratio = waves.total_pressure(2.0) / waves.total_pressure(last)
        self.assertAlmostEqual(ratio, 0.548, places=3)
        self.assertAlmostEqual(1.8 / (1 + 0.2 * last**2), 0.842, places=3)
        self.assertAlmostEqual(np.degrees(np.arcsin(1 / last)), 24.8, delta=0.05)

    def test_limits_of_the_model(self):
        hot = 220 * waves.normal_shock(5)["T"]
        self.assertAlmostEqual(hot, 1276, delta=0.5)
        self.assertAlmostEqual(gas.cp_over_r(hot) / 3.5 - 1, 0.18, delta=0.005)
        self.assertGreater(220 * waves.normal_shock(10)["T"], 4000)

    def test_blast_and_flat_plate(self):
        mach = sqrt(1 + 2.4 / 2.8)
        speed = mach * sqrt(1.4 * R * 288.15)
        density = waves.normal_shock(mach)["rho"]
        self.assertAlmostEqual(mach, 1.363, places=3)
        self.assertAlmostEqual(speed, 463.7, delta=0.06)
        self.assertAlmostEqual(density, 1.625, places=3)
        self.assertAlmostEqual(speed / density, 285.4, delta=0.05)
        self.assertAlmostEqual(speed - speed / density, 178, delta=0.5)

        alpha = radians(5)
        lower = waves.oblique_shock(alpha, 2.5)
        self.check(lower, beta=(27.42, 2), p=(1.380, 3))
        above = waves.mach_after_expansion(2.5, alpha)
        self.assertAlmostEqual(above, 2.723, places=3)
        upper = waves.total_pressure(2.5) / waves.total_pressure(above)
        self.assertAlmostEqual(upper, 0.708, places=3)
        normal = (lower["p"] - upper) / 4.375
        self.assertAlmostEqual(normal, 0.1536, places=4)
        self.assertAlmostEqual(normal * cos(alpha), 0.1530, places=4)
        self.assertAlmostEqual(normal * sin(alpha), 0.0134, places=4)
        slope = 4 / sqrt(2.5**2 - 1)
        self.assertAlmostEqual(slope * alpha, 0.1523, places=4)
        self.assertAlmostEqual(slope * alpha**2, 0.0133, places=4)
        self.assertAlmostEqual(exp(-lower["s"]), lower["p0"], places=12)


if __name__ == "__main__":
    unittest.main()
