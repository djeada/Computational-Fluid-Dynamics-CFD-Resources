"""Every number quoted in notes/applied_mechanics/mechanical_systems/hydraulic_pneumatic.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


hyd = load("plots/hydraulics_pump_system_curve")


class HydraulicPneumaticNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_press(self):
        pressure = 500 / (np.pi * 0.010**2)
        self.quoted(
            (pressure / 1e6, 1.59, 0.005),
            (pressure * np.pi * 0.1**2 / 1e3, 50, 0.01),
            (50 / 100, 0.5, 0),
            (500 * 0.05, 25, 1e-9),
            (40 * 0.5, 20, 0),
        )

    def test_cylinder(self):
        a1, a2 = np.pi * 0.1**2 / 4, np.pi * (0.1**2 - 0.05**2) / 4
        self.quoted(
            (a1, 0.00785, 5e-6),
            (15e3 * a1, 118, 0.5),
            (0.5 / a1, 64, 0.5),
            (15e3 * a2, 88, 0.5),
            (0.5 / a2, 85, 0.5),
            (15e6 * 0.0005 / 1e3, 7.5, 1e-9),
        )

    def test_throttle(self):
        speeds = 1e3 * hyd.throttled_speed(np.array([0.0, 20e3, 40e3]))
        self.quoted(*zip(speeds, (116, 88, 44), (0.5,) * 3))
        needed = 20e3 / (np.pi * 0.063**2 / 4) / 1e6
        self.quoted((needed, 6.4, 0.05), (15 - needed, 8.6, 0.05))

    def test_line(self):
        v = 0.0005 / (np.pi * 0.012**2 / 4)
        re = v * 0.012 / 32e-6
        loss = 64 / re * 5 / 0.012 * 0.5 * 870 * v**2
        self.quoted(
            (v, 4.4, 0.05),
            (re, 1660, 5),
            (64 / re, 0.039, 5e-4),
            (loss / 1e6, 0.14, 0.005),
            (loss / 15e6, 0.01, 0.001),
        )

    def test_accumulator(self):
        self.quoted(
            (10 * 9 / 20, 4.5, 0),
            (hyd.accumulator_oil(10e6, 1.0), 4.5, 0.005),
            (hyd.accumulator_oil(10e6, 1.4), 2.9, 0.05),
            (2 ** (1 / 1.4), 1.64, 0.005),
            (1 - 2.88 / 4.5, 1 / 3, 0.03),
        )

    def test_springs(self):
        oil, oil_hz = hyd.fluid_spring(1.5e9)
        air, air_hz = hyd.fluid_spring(0.84e6)
        self.quoted(
            (oil / 1e7, 1.5, 0.05),
            (air, 8200, 50),
            (oil / air, 1800, 20),
            (500 / oil * 1e3, 0.03, 0.005),
            (oil_hz, 137, 0.5),
            (air_hz, 3.2, 0.05),
        )
        x = np.linspace(0, 0.1, 100001)
        self.quoted((1e3 * np.interp(500, hyd.air_spring_force(x), x), 45, 0.5))

    def test_compressed_air(self):
        r = 700 / 101
        self.quoted((101 * np.log(r), 196, 0.5))
        work = 3.5 * 101 * (r ** (0.4 / 1.4) - 1)
        self.quoted(
            (work, 261, 0.5),
            (work / (101 * np.log(r)), 4 / 3, 0.01),
            (293.15 * r ** (0.4 / 1.4) - 273.15, 236, 1),
        )

    def test_exercises(self):
        area = np.pi * 0.07**2 / 4
        self.quoted(
            (1e3 * np.sqrt(4 * 40e3 / (np.pi * 12e6)), 65, 0.5),
            (1e6 * area, 3848, 1),
            (0.1 * area * 1e4, 3.85, 0.005),
            (0.1 * area * 6e4, 23.1, 0.05),
            (0.04 / area, 10.4, 0.05),
        )
        rod = np.pi * 0.05**2 / 4
        self.quoted(
            (1e6 * rod, 1963, 1), (15e3 * rod, 29.5, 0.05), (0.5 / rod, 255, 0.5)
        )
        torque, rpm = 0.9 * 18e6 * 40e-6 / (2 * np.pi), 0.94 * 50000 / 40
        self.quoted(
            (torque, 103, 0.5),
            (torque, 103.1, 0.05),
            (rpm, 1175, 1e-6),
            (rpm * np.pi / 30, 123.0, 0.05),
            (torque * rpm * np.pi / 30 / 1e3, 12.7, 0.05),
            (18e6 * 50e-3 / 60 / 1e3, 15, 1e-9),
            (0.94 * 0.9, 0.85, 0.005),
        )
        hole = np.pi * 0.0025**2 / 4
        q = hyd.orifice_flow(4e6, hole)
        self.quoted(
            (1e6 * hole, 4.909, 5e-4),
            (1e4 * q, 2.92, 0.005),
            (6e4 * q, 17.5, 0.05),
            (4e6 * q / 1e3, 1.17, 0.005),
            (hyd.orifice_flow(1e6, hole) / q, 0.5, 1e-9),
        )
        mixed = 0.99 / 1500 + 0.01 / 0.84
        self.quoted(
            (mixed, 0.0126, 5e-5), (1 / mixed, 80, 0.5), (1500 * mixed, 20, 1.2)
        )


if __name__ == "__main__":
    unittest.main()
