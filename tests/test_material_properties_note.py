"""Recompute the numbers quoted in the strength of materials note material_properties.md."""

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


curves = load("plots", "materials_stress_strain_curves")


class ModelTests(unittest.TestCase):
    def test_quoted_values(self):
        self.assertAlmostEqual(curves.offset_yield(), 350, delta=0.01)
        eps_e, uts, eps_t, sig_t = curves.ultimate_point()
        self.assertAlmostEqual(eps_e, 0.136, delta=0.0005)
        self.assertAlmostEqual(uts, 516, delta=0.5)
        self.assertAlmostEqual(eps_t, 0.128, delta=0.0005)
        self.assertAlmostEqual(sig_t, 587, delta=0.5)
        pieces = curves.engineering_curve()
        eps, sig = np.concatenate(pieces[::2]), np.concatenate(pieces[1::2])
        self.assertAlmostEqual(curves.toughness(eps, sig), 145, delta=0.5)
        self.assertAlmostEqual(300**2 / 2 / 120e3, 0.375)
        self.assertAlmostEqual(300 / 120e3, 0.0025)
        self.assertAlmostEqual(350**2 / 400e3, 0.31, delta=0.005)

    def test_ultimate_point_meets_considere_for_any_exponent(self):
        # The old grid search ended at three times the yield strength.
        for n in (2.5, 4, 8, 30):
            eps_e, uts, _, sigma = curves.ultimate_point(n=n)
            rate = curves.hardening_rate(sigma, n=n)
            self.assertAlmostEqual(rate / sigma, 1, places=8)
            grid = np.linspace(0.5, 1.5, 2001) * sigma
            eps = curves.ramberg_osgood_strain(grid, n=n)
            self.assertAlmostEqual((grid * np.exp(-eps)).max() / uts, 1, places=8)
            self.assertAlmostEqual(
                np.log1p(eps_e), curves.ramberg_osgood_strain(sigma, n=n)
            )

    def test_rates_and_relaxation(self):
        self.assertAlmostEqual(curves.cowper_symonds(40.4), 2)
        self.assertAlmostEqual(curves.cowper_symonds(1e-3), 1.12, delta=0.005)
        # Integrate d(s)/dt = -s^n with small steps and compare.
        for n in (1, 3, 6):
            s, dt = 1.0, 1e-4
            for _ in range(20000):
                mid = s - 0.5 * dt * s**n
                s -= dt * mid**n
            self.assertAlmostEqual(float(curves.relaxation(2.0, n)), s, places=6)


class EvaluationTests(unittest.TestCase):
    def test_tensile_test(self):
        area = np.pi * 12.5**2 / 4
        neck = np.pi * 8.5**2 / 4
        self.assertAlmostEqual(area, 122.7, delta=0.05)
        self.assertAlmostEqual(38000 / area, 310, delta=0.5)
        self.assertAlmostEqual(58000 / area, 473, delta=0.5)
        self.assertAlmostEqual(neck, 56.7, delta=0.05)
        self.assertAlmostEqual(1 - neck / area, 0.538, delta=0.0005)
        self.assertAlmostEqual(np.log(area / neck), 0.77, delta=0.005)

    def test_glass_and_hardness(self):
        self.assertAlmostEqual(0.75 / (1.12 * np.sqrt(np.pi * 1e-4)), 38, delta=0.5)
        self.assertAlmostEqual(3.45 * 200, 690)

    def test_indices(self):
        quoted = {
            "steel": (26.8, 1.85, 0.76),
            "aluminium": (25.6, 3.08, 1.52),
            "titanium": (25.7, 2.41, 1.09),
            "carbon": (84.4, 7.26, 3.21),
            "softwood": (26.2, 7.90, 5.30),
        }
        rows = {k: v for k, v in curves.MATERIALS.items()}
        for name, values in quoted.items():
            e, rho = next(v[:2] for k, v in rows.items() if k.startswith(name))
            found = [e / rho, e**0.5 / rho, e ** (1 / 3) / rho]
            np.testing.assert_allclose(found, values, atol=0.051, rtol=0.003)
        self.assertAlmostEqual(1.85 / 3.08, 0.60, delta=0.005)
        self.assertAlmostEqual(1.85 / 7.90, 0.23, delta=0.005)


class ExerciseTests(unittest.TestCase):
    def test_true_values_and_resilience(self):
        self.assertAlmostEqual(472.6 * 1.18, 558, delta=0.5)
        self.assertAlmostEqual(np.log(1.18), 0.166, delta=0.0005)
        steel, alu = 355**2 / 420e3, 276**2 / 138e3
        self.assertAlmostEqual(steel, 0.300, delta=0.0005)
        self.assertAlmostEqual(alu, 0.552, delta=0.0005)
        self.assertAlmostEqual(steel * 1e6 / 7850, 38, delta=0.5)
        self.assertAlmostEqual(alu * 1e6 / 2700, 204, delta=0.5)

    def test_plate_and_creep(self):
        ratio = (210 / 69) ** (1 / 3)
        self.assertAlmostEqual(ratio, 1.45, delta=0.005)
        self.assertAlmostEqual(ratio * 2.70 / 7.85, 0.50, delta=0.005)
        lives = [10 ** (2e4 / t - 20) for t in (900, 850)]
        self.assertAlmostEqual(lives[0], 170, delta=5)
        self.assertAlmostEqual(lives[1], 3400, delta=50)
        self.assertAlmostEqual(
            np.exp(250e3 / 8.314 * (1 / 800 - 1 / 850)), 9.1, delta=0.05
        )
        self.assertAlmostEqual(1.2**5, 2.49, delta=0.005)


if __name__ == "__main__":
    unittest.main()
