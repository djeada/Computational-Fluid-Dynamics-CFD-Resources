"""The equations of state and every number quoted in the note about them."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "equation_of_state_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


from scipy.integrate import quad  # noqa: E402

eos = load("algorithms/real_gas_equation_of_state")
A, B = eos.vdw_constants()


class ScriptTests(unittest.TestCase):
    def test_critical_point(self):
        tc, pc, _ = eos.GASES["carbon dioxide"]
        step = 1e-9

        def p(v):
            return eos.vdw_pressure(v, tc, A, B)

        self.assertAlmostEqual(p(3 * B) / pc, 1, places=10)
        self.assertAlmostEqual((p(3 * B + step) - p(3 * B - step)) / pc, 0, places=9)

    def test_equal_areas(self):
        level, liquid, vapour = eos.vdw_saturation(280, A, B)
        area = quad(lambda v: eos.vdw_pressure(v, 280, A, B), liquid, vapour)[0]
        self.assertAlmostEqual(area / (level * (vapour - liquid)), 1, places=8)
        for v in (liquid, vapour):
            self.assertAlmostEqual(eos.vdw_pressure(v, 280, A, B) / level, 1, places=8)
        self.assertAlmostEqual(level / 1e6, 5.26, places=2)

    def test_peng_robinson(self):
        for gas, (tc, pc, omega) in eos.GASES.items():
            self.assertAlmostEqual(eos.peng_robinson_z(1.0, 320, gas), 1, places=6)
            # The acentric factor is defined by the vapour pressure at 0.7 Tc; here
            # check the pressure equation itself at the returned volume.
            t, p = 320.0, 8e6
            v = eos.peng_robinson_z(p, t, gas) * eos.R_U * t / p
            kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
            alpha = (1 + kappa * (1 - np.sqrt(t / tc))) ** 2
            a = 0.45724 * (eos.R_U * tc) ** 2 / pc * alpha
            b = 0.07780 * eos.R_U * tc / pc
            back = eos.R_U * t / (v - b) - a / (v * (v + b) + b * (v - b))
            self.assertAlmostEqual(back / p, 1, places=8)


class NoteNumberTests(unittest.TestCase):
    def test_ideal_gas(self):
        air, helium = (101325 / (r * 288.15) for r in (287, 2077))
        self.assertAlmostEqual(air, 1.225, places=3)
        self.assertAlmostEqual(helium, 0.169, places=3)
        self.assertAlmostEqual(8314.5 / 28.97, 287, delta=0.1)
        hot = 101325 / (287 * 373.15)
        self.assertAlmostEqual(hot, 0.946, places=3)
        self.assertAlmostEqual(1000 * (air - helium), 1056, delta=1)
        self.assertAlmostEqual(1000 * (air - hot), 279, delta=1)
        self.assertAlmostEqual(1.4 * 287 / 0.4, 1005, delta=0.6)
        self.assertAlmostEqual(np.sqrt(1.4 * 287 * 288.15), 340, delta=0.5)

    def test_compressor(self):
        t2 = 300 * 8 ** (0.4 / 1.4)
        self.assertAlmostEqual(t2, 543, delta=0.5)
        self.assertAlmostEqual(1e5 / 287 / 300, 1.161, places=3)
        self.assertAlmostEqual(8e5 / 287 / t2, 5.13, places=2)
        self.assertAlmostEqual(8 ** (1 / 1.4), 4.4, delta=0.05)

    def test_atmosphere(self):
        self.assertAlmostEqual(9.81 / 287 / 0.0065, 5.26, places=2)
        self.assertAlmostEqual(eos.atmosphere(5000)[1] / 1e3, 54.0, places=1)
        self.assertAlmostEqual(eos.atmosphere(11000)[2], 0.364, places=3)
        self.assertAlmostEqual(eos.atmosphere(11000)[2] / 1.225, 0.30, places=2)
        t, p, rho = eos.atmosphere(1600)
        self.assertAlmostEqual(float(t), 277.75, places=2)
        self.assertAlmostEqual(p / 1e3, 83.5, places=1)
        self.assertAlmostEqual(rho, 1.048, places=3)
        self.assertAlmostEqual(rho / 1.225, 0.86, places=2)

    def test_carbon_dioxide(self):
        self.assertAlmostEqual(A, 0.3657, places=4)
        self.assertAlmostEqual(B * 1e5, 4.29, delta=0.006)
        v = 5e-4
        ideal = eos.R_U * 300 / v
        self.assertAlmostEqual(0.04401 / v, 88, delta=0.1)
        self.assertAlmostEqual(ideal / 1e6, 4.99, places=2)
        self.assertAlmostEqual(eos.R_U * 300 / (v - B) / 1e6, 5.46, places=2)
        self.assertAlmostEqual(A / v**2 / 1e6, 1.46, places=2)
        real = eos.vdw_pressure(v, 300, A, B)
        self.assertAlmostEqual(real / 1e6, 3.99, places=2)
        self.assertAlmostEqual(ideal / real - 1, 0.25, places=2)

    def test_compressibility(self):
        z = eos.peng_robinson_z
        self.assertAlmostEqual(z(5e6, 320, "nitrogen"), 1, delta=0.01)
        self.assertAlmostEqual(z(5e6, 320, "methane"), 0.92, places=2)
        self.assertAlmostEqual(z(5e6, 320, "carbon dioxide"), 0.75, places=2)
        self.assertLess(z(10e6, 320, "carbon dioxide"), 0.40)

    def test_liquids_and_exercises(self):
        self.assertAlmostEqual(1480**2 * 10 / 1e6, 22, delta=0.1)
        m = 2e7 * 0.012 / (287 * 293)
        self.assertAlmostEqual(m, 2.85, places=2)
        self.assertAlmostEqual(m / 1.03, 2.77, places=2)
        volume = 0.1 * 1.672 + 0.9 * 0.001043
        self.assertAlmostEqual(1 / volume, 5.95, places=2)
        self.assertAlmostEqual(0.1672 / volume, 0.994, places=3)
        wrong = 0.1 / 1.672 + 0.9 / 0.001043
        self.assertAlmostEqual(wrong, 863, delta=0.5)
        self.assertAlmostEqual(wrong * volume, 145, delta=0.5)
        self.assertAlmostEqual(A / (eos.R_U * B), 1026, delta=1)


if __name__ == "__main__":
    unittest.main()
