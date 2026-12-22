"""Recompute the numbers quoted in the strength of materials note axial_loading.md."""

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


bar = load("algorithms", "materials_axial_bar_fem")


class CableTests(unittest.TestCase):
    def test_own_weight_and_payload(self):
        stress, moved = bar.hanging_cable(np.array([0.0, 1000.0]))
        self.assertAlmostEqual(stress[0] / 1e6, 77, delta=0.5)
        self.assertAlmostEqual(stress[1], 0)
        self.assertAlmostEqual(moved[1], 0.19, delta=0.005)
        stress, moved = bar.hanging_cable(np.array([0.0, 1000.0]), 40e3)
        self.assertAlmostEqual(stress[0] / 1e6, 157, delta=0.5)
        self.assertAlmostEqual(moved[1], 0.59, delta=0.005)
        load = 20 * 80 * 9.81
        self.assertAlmostEqual(load / 1e3, 15.7, delta=0.05)
        self.assertAlmostEqual(load * 1000 / (200e9 * 500e-6), 0.16, delta=0.005)


class TaperTests(unittest.TestCase):
    def test_quoted_values(self):
        self.assertAlmostEqual(bar.taper_exact() * 1e3, 0.275, delta=0.0005)
        self.assertAlmostEqual(bar.taper_fem(1) * 1e3, 0.250, delta=0.0005)
        self.assertAlmostEqual(bar.taper_fem(4) * 1e3, 0.272, delta=0.0005)
        self.assertAlmostEqual(
            1 - bar.taper_fem(1) / bar.taper_exact(), 0.09, delta=0.005
        )

    def test_bar_without_taper(self):
        # The old closed form was 0/0 for equal widths.
        exact = bar.taper_exact(w0=0.03, w1=0.03)
        self.assertAlmostEqual(exact / bar.taper_fem(3, w0=0.03, w1=0.03), 1, places=10)
        near = bar.taper_exact(w0=0.03, w1=0.03 * (1 + 1e-7))
        self.assertAlmostEqual(near / exact, 1, places=6)


class WallTests(unittest.TestCase):
    def test_force_and_heating(self):
        f1, f2 = 0.4 / (200e9 * 600e-6), 0.3 / (70e9 * 900e-6)
        self.assertAlmostEqual(f1 * 1e9, 3.33, delta=0.005)
        self.assertAlmostEqual(f2 * 1e9, 4.76, delta=0.005)
        n1 = 60 * f2 / (f1 + f2)
        self.assertAlmostEqual(n1, 35.3, delta=0.05)
        growth = 12e-6 * 30 * 0.4 + 23e-6 * 30 * 0.3
        self.assertAlmostEqual(growth * 1e3, 0.351, delta=0.0005)
        nt = -growth / (f1 + f2) / 1e3
        self.assertAlmostEqual(nt, -43.4, delta=0.05)
        self.assertAlmostEqual(n1 + nt, -8.1, delta=0.05)
        self.assertAlmostEqual(n1 - 60 + nt, -68.1, delta=0.05)
        self.assertAlmostEqual((n1 + nt) / 0.6, -13.4, delta=0.05)
        self.assertAlmostEqual((n1 - 60 + nt) / 0.9, -75.6, delta=0.05)
        joint = nt * 1e3 * f1 + 12e-6 * 30 * 0.4
        self.assertAlmostEqual(joint * 1e6, -0.5, delta=0.05)
        self.assertAlmostEqual(0.5 * 60e3 * n1 * 1e3 * f1, 3.53, delta=0.005)

    def test_filled_tube(self):
        steel, concrete = np.pi * (60**2 - 50**2) / 4, np.pi * 50**2 / 4
        ks, kc = 200 * steel, 25 * concrete
        self.assertAlmostEqual(200 * ks / (ks + kc), 155.8, delta=0.06)
        self.assertAlmostEqual(200e3 * 200 / (ks + kc), 180, delta=0.5)
        self.assertAlmostEqual(200e3 * 25 / (ks + kc), 22.5, delta=0.05)
        self.assertAlmostEqual(1.25e-3 * (ks + kc), 277, delta=0.5)

    def test_hole(self):
        kt = 2 + 0.8**3
        self.assertAlmostEqual(kt, 2.51, delta=0.005)
        self.assertAlmostEqual(kt * 50, 126, delta=0.5)
        self.assertAlmostEqual(180 * 400 / kt / 1e3, 28.7, delta=0.05)


class ImpactTests(unittest.TestCase):
    def test_energy_estimate(self):
        k = 200e9 * np.pi * 0.02**2 / 4 / 2
        static = 10 * 9.81 / k
        self.assertAlmostEqual(static * 1e6, 3.1, delta=0.05)
        bracket = 1 + np.sqrt(1 + 0.1 / static)
        self.assertAlmostEqual(bracket, 180, delta=1)
        self.assertAlmostEqual(bar.impact_energy(10, 0.05) / 1e6, 56, delta=0.5)

    def test_waves_exceed_the_estimate_and_match_the_exact_peak(self):
        time, stress = bar.impact_waves(10, 0.05)
        peak = stress.max() / 1e6
        self.assertAlmostEqual(peak, 108, delta=0.5)
        speed = np.sqrt(2 * 9.81 * 0.05)
        first = speed * np.sqrt(200e9 * 7850) / 1e6
        self.assertAlmostEqual(first, 39, delta=0.5)
        ratio = 7850 * np.pi * 0.02**2 / 4 * 2 / 10
        self.assertAlmostEqual(1 / ratio, 2, delta=0.05)
        # Exact without gravity: 2 s0 (1 + exp(-2 m/M)) when the second wave arrives.
        self.assertAlmostEqual(peak, 2 * first * (1 + np.exp(-2 * ratio)), delta=0.6)

    def test_heavy_mass_recovers_the_estimate(self):
        _, stress = bar.impact_waves(1000, 0.05, trips=40)
        self.assertAlmostEqual(
            stress.max() / bar.impact_energy(1000, 0.05), 1, delta=0.1
        )


class ExerciseTests(unittest.TestCase):
    def test_exercises(self):
        self.assertAlmostEqual(
            30e3 * 1000 / 400 / 200e3 - 20e3 * 500 / 200 / 200e3, 0.125
        )
        self.assertAlmostEqual(70e3 * 23e-6 * 60, 96.6)
        self.assertAlmostEqual(23e-6 * 60 * 500, 0.69)
        self.assertAlmostEqual(70e3 * 0.49 / 500, 68.6)
        self.assertAlmostEqual(0.2 / 0.69, 0.29, delta=0.005)
        self.assertAlmostEqual(1770e6 / (7850 * 9.81) / 1e3, 23.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
