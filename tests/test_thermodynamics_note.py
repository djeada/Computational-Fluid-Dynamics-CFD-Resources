"""The gas model and every number quoted in the thermodynamics note."""

import importlib.util
import unittest
from math import log, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1] / "scripts/plots/gas_thermodynamics/main.py"
spec = importlib.util.spec_from_file_location("gas_thermodynamics", PATH)
gas = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gas)

CP, R = gas.CP, gas.R


class GasModelTests(unittest.TestCase):
    def test_limits_of_the_specific_heat(self):
        self.assertAlmostEqual(gas.cp_over_r(50.0), 3.5, places=12)
        # A fully excited oscillator adds R, so c_p tends to 9/2 R.
        self.assertAlmostEqual(gas.cp_over_r(1e6), 4.5, places=4)
        self.assertAlmostEqual(gas.gamma_of(50.0), 1.4, places=12)

    def test_quoted_specific_heats(self):
        for temperature, percent in ((400, 1), (600, 5), (1000, 13), (2000, 23)):
            rise = 100 * (gas.cp_over_r(temperature) / 3.5 - 1)
            self.assertAlmostEqual(rise, percent, delta=0.5)
        self.assertAlmostEqual(gas.gamma_of(1000), 1.34, places=2)
        for temperature in (850, 1400):  # Exercise 3
            rise = 100 * (gas.cp_over_r(temperature) / 3.5 - 1)
            self.assertTrue(9.5 < rise < 20.5)

    def test_variable_and_constant_heat_agree_when_cold(self):
        warm = [gas.isentropic_temperature(80.0, 2.0, c) for c in (True, False)]
        self.assertAlmostEqual(*warm, places=5)


class NoteNumberTests(unittest.TestCase):
    def test_introduction(self):
        self.assertLess(30**2 / (2 * CP), 0.5)
        self.assertAlmostEqual(250**2 / (2 * CP), 31, delta=0.2)
        self.assertGreater(0.2 * 9 * 217, 300)

    def test_specific_heats(self):
        self.assertAlmostEqual(CP, 1004.5, places=6)
        self.assertAlmostEqual(CP - R, 717.5, places=6)

    def test_compressor(self):
        ideal = gas.isentropic_temperature(288.15, 10)
        self.assertAlmostEqual(ideal, 556.3, delta=0.05)
        self.assertAlmostEqual(CP * (ideal - 288.15) / 1e3, 269.4, delta=0.05)
        self.assertAlmostEqual(CP * 311.85 / 1e3, 313.3, delta=0.06)
        self.assertAlmostEqual((ideal - 288.15) / 311.85, 0.860, places=3)
        self.assertAlmostEqual(CP * log(600 / 288.15), 736.8, delta=0.06)
        self.assertAlmostEqual(R * log(10), 660.8, delta=0.06)
        self.assertAlmostEqual(gas.entropy(600, 10), 75.9, delta=0.05)
        self.assertAlmostEqual(CP * (600 - ideal) / 1e3, 43.9, delta=0.05)
        real = gas.isentropic_temperature(288.15, 10, constant=False)
        self.assertAlmostEqual(real, 551.6, delta=0.05)
        work = R * gas.quad(gas.cp_over_r, 288.15, 600)[0]
        self.assertAlmostEqual(work / 1e3, 319, delta=0.5)

    def test_energy_split_and_top_speed(self):
        self.assertLess(1 - 1 / (1 + 0.2 * 0.09), 0.02)
        self.assertAlmostEqual(1 - 1 / 1.2, 1 / 6)
        self.assertAlmostEqual(sqrt(5), 2.24, places=2)
        self.assertAlmostEqual(sqrt(2 * CP * 300), 776, delta=0.5)

    def test_airliner(self):
        total = 250 + 250**2 / (2 * CP)
        density = 50e3 / (R * 250)
        self.assertAlmostEqual(total, 281.1, delta=0.05)
        self.assertAlmostEqual(sqrt(1.4 * R * 250), 316.9, delta=0.05)
        self.assertAlmostEqual(250 / 316.9, 0.789, places=3)
        self.assertAlmostEqual(density, 0.697, places=3)
        pressure = 50 * (total / 250) ** 3.5
        bernoulli = 50 + 0.5 * density * 250**2 / 1e3
        self.assertAlmostEqual(pressure, 75.4, delta=0.05)
        self.assertAlmostEqual(bernoulli, 71.8, delta=0.05)
        self.assertAlmostEqual(pressure - bernoulli, 3.6, delta=0.05)
        self.assertAlmostEqual((pressure - bernoulli) / (pressure - 50), 1 / 7, 2)
        self.assertAlmostEqual(-R * log(0.9), 30.2, delta=0.05)

    def test_exercises(self):
        cv = 2077 / (2 / 3)
        self.assertAlmostEqual(cv, 3115.5, places=6)
        self.assertAlmostEqual(sqrt(2 * (cv + 2077) * 300), 1765, delta=0.5)
        self.assertAlmostEqual(CP * log(3), 1103.6, delta=0.05)
        self.assertAlmostEqual(717.5 * log(3), 788.3, delta=0.05)
        self.assertAlmostEqual(R * log(3), 315.3, delta=0.05)
        ideal = gas.isentropic_temperature(1400, 1 / 8)
        self.assertAlmostEqual(ideal, 772.9, delta=0.05)
        self.assertAlmostEqual(CP * 550 / 1e3, 552.5, delta=0.05)
        self.assertAlmostEqual(550 / (1400 - ideal), 0.877, places=3)
        self.assertAlmostEqual(CP * log(850 / 1400), -501.2, delta=0.05)
        self.assertAlmostEqual(R * log(8), 596.8, delta=0.05)
        self.assertAlmostEqual(9.81 / CP, 9.77e-3, delta=5e-6)


if __name__ == "__main__":
    unittest.main()
