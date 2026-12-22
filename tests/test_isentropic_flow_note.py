"""The nozzle solver and every number quoted in the isentropic-flow note."""

import importlib.util
import unittest
from math import log, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
PATH = Path(__file__).resolve().parents[1] / "scripts/plots/nozzle_flow/main.py"
spec = importlib.util.spec_from_file_location("nozzle_flow", PATH)
nozzle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nozzle)

R, CP = 287.0, 1004.5
FLOW = sqrt(1.4 / R) / 1.2**3  # 0.04042 in the note


def speed(mach, total_temperature):
    return mach * sqrt(1.4 * R * total_temperature * nozzle.temperature_ratio(mach))


class SolverTests(unittest.TestCase):
    def test_inverse_of_the_area_relation(self):
        for mach in (0.01, 0.4, 0.99, 1.01, 3.0, 60.0):
            ratio = nozzle.area_ratio(mach)
            found = nozzle.mach_from_area_ratio(ratio, mach > 1)
            self.assertAlmostEqual(float(found) / mach, 1, places=6)
        with self.assertRaises(ValueError):
            nozzle.mach_from_area_ratio(0.5, False)

    def test_mass_and_exit_pressure_at_every_back_pressure(self):
        x = np.linspace(0, 2, 201)
        for back in (0.97, 0.9, 0.8, 0.6, 0.52):
            mach, pressure = nozzle.nozzle_state(x, back)
            # rho V A / (p0 / sqrt(T0)) is the same at all sections, also past a shock.
            area = nozzle.nozzle_height(x) / nozzle.H_THROAT
            flux = pressure * mach * area / np.sqrt(nozzle.temperature_ratio(mach))
            np.testing.assert_allclose(flux, flux[0], rtol=1e-6)
            self.assertAlmostEqual(pressure[-1], back, places=6)
            expected = nozzle.mass_flow(back, 2.0) * nozzle.pressure_ratio(1)
            expected /= sqrt(nozzle.temperature_ratio(1))
            self.assertAlmostEqual(flux[0], expected, places=6)

    def test_shock_position_is_refused_outside_its_range(self):
        for back in (0.95, 0.3):
            with self.assertRaises(ValueError):
                nozzle.shock_position(back)

    def test_shock_moves_down_as_the_pressure_falls(self):
        areas = [nozzle.shock_position(back)[1] for back in (0.9, 0.8, 0.6, 0.52)]
        self.assertTrue(np.all(np.diff(areas) > 0))


class NoteNumberTests(unittest.TestCase):
    def test_table(self):
        rows = """0.3 0.9823 0.9395 0.9564 2.0351
        0.5 0.9524 0.8430 0.8852 1.3398
        0.8 0.8865 0.6560 0.7400 1.0382
        1 0.8333 0.5283 0.6339 1
        1.5 0.6897 0.2724 0.3950 1.1762
        2 0.5556 0.1278 0.2300 1.6875
        3 0.3571 0.0272 0.0762 4.2346"""
        for row in rows.splitlines():
            mach, *quoted = map(float, row.split())
            temperature = nozzle.temperature_ratio(mach)
            values = [temperature, nozzle.pressure_ratio(mach), temperature**2.5]
            values.append(nozzle.area_ratio(mach))
            np.testing.assert_allclose(values, quoted, atol=5.1e-5, rtol=0)

    def test_area_velocity_example(self):
        self.assertAlmostEqual(1 / (1 - 0.25), 1.33, places=2)
        self.assertAlmostEqual(1 / (4 - 1), 0.33, places=2)

    def test_choking(self):
        self.assertAlmostEqual(FLOW, 0.04042, places=5)
        self.assertAlmostEqual(nozzle.mass_flow(0.6), 0.989, places=3)
        self.assertEqual(nozzle.mass_flow(0.3), 1.0)
        quoted = (0.937, 0.513, 0.094)
        np.testing.assert_allclose(nozzle.critical_pressures(), quoted, atol=5e-4)

    def test_worked_example(self):
        flow = FLOW * 1e6 * 1e-3 / sqrt(500)
        self.assertAlmostEqual(flow, 1.808, places=3)
        throat = 500 / 1.2
        density = 1e6 * nozzle.pressure_ratio(1) / (R * throat)
        self.assertAlmostEqual(throat, 416.7, delta=0.05)
        self.assertAlmostEqual(speed(1, 500), 409.2, delta=0.05)
        self.assertAlmostEqual(density, 4.418, places=3)
        self.assertAlmostEqual(density * speed(1, 500) * 1e-3, flow, places=9)
        slow, fast = nozzle.mach_from_area_ratio(2.0, [False, True])
        self.assertAlmostEqual(slow, 0.306, places=3)
        self.assertAlmostEqual(fast, 2.197, places=3)
        cold = 500 * nozzle.temperature_ratio(fast)
        exit_pressure = 1e6 * nozzle.pressure_ratio(fast)
        exit_speed = speed(fast, 500)
        self.assertAlmostEqual(cold, 254.4, delta=0.05)
        self.assertAlmostEqual(exit_pressure / 1e3, 93.9, delta=0.05)
        self.assertAlmostEqual(exit_speed / fast, 319.7, delta=0.05)
        self.assertAlmostEqual(exit_speed, 702.5, delta=0.05)
        self.assertAlmostEqual(exit_speed**2 / 2e3, 246.7, delta=0.05)
        self.assertAlmostEqual(CP * (500 - cold), exit_speed**2 / 2, places=5)
        outside = 101325
        surplus = (exit_pressure - outside) * 20e-4
        self.assertAlmostEqual(flow * exit_speed, 1270, delta=0.5)
        self.assertAlmostEqual(surplus, -15, delta=0.5)
        thrust = flow * exit_speed + surplus
        self.assertAlmostEqual(thrust, 1255, delta=0.5)
        rest = (1e6 * nozzle.pressure_ratio(1) - outside) * 1e-3
        self.assertAlmostEqual(flow * speed(1, 500), 740, delta=0.5)
        self.assertAlmostEqual(rest, 427, delta=0.5)
        self.assertAlmostEqual(flow * speed(1, 500) + rest, 1167, delta=0.6)
        gain = thrust / (flow * speed(1, 500) + rest) - 1
        self.assertAlmostEqual(gain, 0.076, places=3)

    def test_shock_at_the_lip(self):
        fast = float(nozzle.mach_from_area_ratio(2.0, True))
        ratio = 0.101325 / nozzle.pressure_ratio(fast)
        normal = sqrt(1 + (ratio - 1) * 2.4 / 2.8)
        beta = np.arcsin(normal / fast)
        self.assertAlmostEqual(np.degrees(beta), 28, delta=0.1)
        top = normal**2 - 1
        turn = np.arctan(
            2 / np.tan(beta) * top / (fast**2 * (1.4 + np.cos(2 * beta)) + 2)
        )
        self.assertAlmostEqual(np.degrees(turn), 1.3, delta=0.05)

    def test_shock_inside(self):
        mach, area = nozzle.shock_position(0.8)
        self.assertAlmostEqual(mach, 1.656, places=3)
        self.assertAlmostEqual(area, 1.297, places=3)
        loss = nozzle.shock_total_pressure(mach)
        self.assertAlmostEqual(loss, 0.8737, places=4)
        self.assertAlmostEqual(0.8 / loss, 0.9156, places=4)
        exit_mach = nozzle.nozzle_state(np.array([2.0]), 0.8)[0][0]
        self.assertAlmostEqual(exit_mach, 0.357, places=3)
        self.assertAlmostEqual(300 * nozzle.temperature_ratio(5.0), 50)

    def test_exercises(self):
        mach = nozzle.mach_from_pressure(0.6)
        area = pi * 0.01**2
        self.assertAlmostEqual(mach, 0.886, places=3)
        exit_temperature = 300 * nozzle.temperature_ratio(mach)
        density = 3e5 / (R * exit_temperature)
        self.assertAlmostEqual(exit_temperature, 259.3, delta=0.05)
        self.assertAlmostEqual(speed(mach, 300), 286.1, delta=0.05)
        self.assertAlmostEqual(density, 4.032, delta=2e-3)
        partial = density * speed(mach, 300) * area
        full = FLOW * 5e5 * area / sqrt(300)
        self.assertAlmostEqual(partial, 0.362, places=3)
        self.assertAlmostEqual(full, 0.367, places=3)
        self.assertAlmostEqual(full / partial - 1, 0.012, places=3)

        slow, fast = nozzle.mach_from_area_ratio(4.0, [False, True])
        first, second, design = nozzle.critical_pressures(4.0)
        self.assertAlmostEqual(fast, 2.940, places=3)
        self.assertAlmostEqual(slow, 0.147, places=3)
        self.assertAlmostEqual(design, 0.02979, places=5)
        self.assertAlmostEqual(0.101325 / design, 3.40, places=2)
        self.assertAlmostEqual(nozzle.shock_pressure(fast), 9.92, places=2)
        self.assertAlmostEqual(first, 0.985, places=3)
        self.assertAlmostEqual(second, 0.295, delta=6e-4)

        self.assertLess(101.325 / 250, 0.528)
        time_constant = 1 / (FLOW * R * sqrt(300) * area)
        self.assertAlmostEqual(time_constant, 15.8, delta=0.05)
        self.assertAlmostEqual(time_constant * log(2), 11, delta=0.05)

        step = 1e-3
        area = nozzle.nozzle_height(1 + np.array([-step, step])) / nozzle.H_THROAT
        ends = nozzle.mach_from_area_ratio(area, [False, True])
        self.assertAlmostEqual(np.diff(ends)[0] / (2 * step), sqrt(1.2), places=3)
        self.assertAlmostEqual(sqrt(1.2), 1.095, places=3)


if __name__ == "__main__":
    unittest.main()
