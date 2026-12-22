"""Recompute the numbers quoted in the strength of materials note fatigue.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(category, name):
    path = SCRIPTS / category / name / "main.py"
    spec = importlib.util.spec_from_file_location(f"{name}_for_note", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fatigue = load("plots", "fatigue_sn_and_goodman")


MPA = 1e6
S_E = fatigue.endurance_limits()[1]


class ShaftTests(unittest.TestCase):
    def test_axle_turns(self):
        self.assertAlmostEqual(1e6 / np.pi / 1e3, 320, delta=5)

    def test_marin_and_line(self):
        factors = list(fatigue.marin_factors().values())
        np.testing.assert_allclose(factors, [0.828, 0.862, 1, 1, 0.897], atol=5e-4)
        self.assertAlmostEqual(S_E / MPA, 192, delta=0.5)
        a, b = fatigue.basquin_constants(S_E)
        self.assertAlmostEqual(a / MPA, 1398, delta=0.5)
        self.assertAlmostEqual(b, -0.1437, delta=5e-5)
        self.assertAlmostEqual(
            fatigue.fatigue_strength_fraction() * 600, 518, delta=0.5
        )
        life = float(fatigue.cycles_to_failure(250 * MPA, S_E))
        self.assertAlmostEqual(life / 1e5, 1.59, delta=0.005)
        self.assertLess(life / 1500 / 60, 2)
        self.assertAlmostEqual(1.1 ** (1 / b), 0.5, delta=0.02)
        self.assertAlmostEqual(3.04 * 600**-0.217 / factors[0], 0.92, delta=0.005)

    def test_size_factor_of_large_shafts(self):
        # The formula for up to 51 mm was applied to every diameter.
        value = list(fatigue.marin_factors(d=0.100).values())[1]
        self.assertAlmostEqual(value, 1.51 * 100**-0.157)
        with self.assertRaises(ValueError):
            fatigue.marin_factors(d=0.300)

    def test_mean_stress(self):
        point = 100 * MPA, 150 * MPA, S_E
        self.assertAlmostEqual(fatigue.safety_goodman(*point), 1.30, delta=0.005)
        self.assertAlmostEqual(fatigue.safety_gerber(*point), 1.61, delta=0.005)
        self.assertAlmostEqual(fatigue.safety_soderberg(*point), 1.17, delta=0.005)
        self.assertAlmostEqual(fatigue.safety_yield(*point[:2]), 1.80, delta=0.005)

    def test_mean_beyond_the_ultimate_strength(self):
        # A negative denominator used to give a negative amplitude and a finite life.
        value = fatigue.goodman_equivalent_amplitude(50 * MPA, 700 * MPA)
        self.assertEqual(value, np.inf)
        self.assertEqual(fatigue.cycles_to_failure(value, S_E), 0)


class VariableLoadTests(unittest.TestCase):
    def test_blocks(self):
        lives = fatigue.cycles_to_failure(np.array([300, 250, 220]) * MPA, S_E)
        np.testing.assert_allclose(lives, [4.48e4, 1.59e5, 3.87e5], rtol=0.004)
        share = np.array([2000, 10000, 50000]) / lives
        np.testing.assert_allclose(share, [0.045, 0.063, 0.129], atol=6e-4)
        self.assertAlmostEqual(share.sum(), 0.237, delta=0.0005)
        self.assertAlmostEqual(1 / share.sum(), 4.2, delta=0.05)

    def test_random_history(self):
        cycles = fatigue.rainflow(fatigue.random_history(), repeating=True)
        total, amplitude, counts, damage = fatigue.miner_damage(cycles, S_E)
        self.assertAlmostEqual(counts.sum(), 200)
        self.assertAlmostEqual(counts[amplitude <= S_E].sum() / 200, 0.91, delta=0.005)
        largest = np.isclose(amplitude, amplitude.max())
        self.assertAlmostEqual(counts[largest].sum(), 1)
        self.assertAlmostEqual(damage[largest].sum() / total, 0.65, delta=0.005)
        self.assertAlmostEqual(1 / total, 3800, delta=20)


class CrackTests(unittest.TestCase):
    def test_growth(self):
        for start, life in ((0.5, 176), (1, 116), (2, 73)):
            cycles, depth = fatigue.crack_growth(start * 1e-3, 200)
            self.assertAlmostEqual(cycles[-1] / 1e3, life, delta=0.5)
            self.assertAlmostEqual(depth[-1] * 1e3, 22.8, delta=0.05)
        cycles, depth = fatigue.crack_growth(1e-3, 200)
        half = np.interp(cycles[-1] / 2, cycles, depth) * 1e3
        self.assertAlmostEqual(half, 2.7, delta=0.05)
        rate = np.gradient(depth, cycles)[0]
        self.assertAlmostEqual(rate * 1e9, 14, delta=0.5)

    def test_closed_form_solves_the_paris_law(self):
        cycles, depth = fatigue.crack_growth(1e-3, 200, steps=4000)
        k = fatigue.CRACK_Y * 200 * np.sqrt(np.pi * depth)
        rate = np.diff(depth) / np.diff(cycles)
        exact = fatigue.PARIS_C * k**fatigue.PARIS_M
        np.testing.assert_allclose(rate, np.sqrt(exact[1:] * exact[:-1]), rtol=1e-3)
        with self.assertRaises(ValueError):
            fatigue.crack_growth(0.03, 200)

    def test_strain_life(self):
        self.assertAlmostEqual(fatigue.strain_life(0.005), 3900, delta=30)
        self.assertAlmostEqual(fatigue.strain_life(0.005, 100), 3500, delta=30)
        self.assertAlmostEqual((0.6 * 200) ** (1 / 0.51) / 2, 6000, delta=50)

    def test_weld(self):
        life = 2e6 * (71 / 60) ** 3
        self.assertAlmostEqual(life / 1e6, 3.3, delta=0.05)
        self.assertAlmostEqual(life / 2 / 86400, 19, delta=0.5)
        self.assertAlmostEqual(2 * 3600 * 24 * 365 / 1e6, 63, delta=0.5)
        self.assertAlmostEqual(71 * (2 / 5) ** (1 / 3), 52.3, delta=0.05)


class ExerciseTests(unittest.TestCase):
    def test_hot_rolled_bar(self):
        surface, size = 57.7 * 500**-0.718, 1.24 * 40**-0.107
        self.assertAlmostEqual(surface, 0.666, delta=0.0005)
        self.assertAlmostEqual(size, 0.836, delta=0.0005)
        self.assertAlmostEqual(surface * size * 0.814 * 250, 113, delta=0.5)

    def test_finite_life(self):
        value = float(fatigue.goodman_equivalent_amplitude(200 * MPA, 150 * MPA))
        self.assertAlmostEqual(value / MPA, 266.7, delta=0.05)
        life = float(fatigue.cycles_to_failure(value, S_E))
        self.assertAlmostEqual(life / 1e5, 1.02, delta=0.005)
        self.assertAlmostEqual(
            float(fatigue.safety_goodman(200 * MPA, 150 * MPA, S_E)), 0.77, delta=0.005
        )

    def test_reduced_blocks(self):
        b = fatigue.basquin_constants(S_E)[1]
        scale = (4.23 / 20) ** (-b)
        self.assertAlmostEqual(scale, 0.80, delta=0.005)
        lives = fatigue.cycles_to_failure(np.array([240, 200, 176]) * MPA, S_E)
        damage = (np.array([2000, 10000, 50000]) / lives).sum()
        self.assertAlmostEqual(1 / damage, 44, delta=0.6)

    def test_halved_range(self):
        cycles, depth = fatigue.crack_growth(1e-3, 100)
        self.assertAlmostEqual(cycles[-1] / 1e6, 1.05, delta=0.005)
        self.assertAlmostEqual(depth[-1] * 1e3, 91.4, delta=0.05)
        ratio = cycles[-1] / fatigue.crack_growth(1e-3, 200)[0][-1]
        self.assertAlmostEqual(ratio, 9.1, delta=0.05)


if __name__ == "__main__":
    unittest.main()
