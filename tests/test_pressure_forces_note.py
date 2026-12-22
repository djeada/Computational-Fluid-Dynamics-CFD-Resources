"""Numbers quoted in the note on pressure forces."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(path):
    spec = importlib.util.spec_from_file_location(
        path.replace("/", "_"), ROOT / "scripts" / path / "main.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


sf = load("algorithms/fluid_loading_surface_force_integration")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_lid(self):
        force = 9810 * 5 * np.pi
        self.near(force / 1e3, 154.1, 0.05)
        self.near((np.pi / 4) / (5 * np.pi), 0.05, 1e-12)
        self.near(force * 1.05 / 1e3, 161.8, 0.05)
        self.near(1 - 1 / 1.05, 0.05, 0.003)
        self.near(1 - 1 / 1.25, 0.2, 1e-12)
        self.near(50e3 / 9810, 5.1, 0.05)

    def test_second_moments(self):
        y = np.linspace(-0.5, 0.5, 200001)
        self.near(np.trapezoid(y**2, y), 1 / 12, 1e-8)
        self.near(np.trapezoid(y**2 * 2 * np.sqrt(0.25 - y**2), y), np.pi / 64, 1e-7)
        t = np.linspace(0, 1, 200001)
        self.near(np.trapezoid((t - 2 / 3) ** 2 * t, t), 1 / 36, 1e-8)

    def test_radial_gate(self):
        f_h, f_v = sf.gate_loads_exact()
        self.near([f_h / 1e6, f_v / 1e6], [1.413, 0.256], 5e-4)
        force, moment = sf.gate_loads()
        self.near(force / 1e6, [f_h / 1e6, f_v / 1e6], 1e-4)
        self.near(moment, 0, 1e-3)
        self.near(np.radians(60) - np.sin(np.radians(60)), 0.1812, 5e-5)
        self.near(np.degrees(np.arctan2(f_v, f_h)), 10.3, 0.05)
        size = np.hypot(f_h, f_v)
        self.near([size / 1e6, size / 9.81e3], [1.44, 146], [0.005, 0.5])

    def test_cylinder(self):
        force, _ = sf.loads_for(512, "circulation")
        self.near(force[1], 6283, 0.5)
        self.near(sf.loads_for(36, "potential")[0][0], 0, 1e-9)
        exact = sf.RHO * sf.U_INF * 0.5 * 2 * np.pi * sf.RADIUS * sf.U_INF
        errors = [exact - sf.loads_for(n, "circulation")[0][1] for n in (64, 128)]
        self.near(errors[0] / errors[1], 4, 0.05)

    def test_separated_drag(self):
        s = np.sqrt(2.2 / 4)
        self.near([s, np.degrees(np.arcsin(s))], [0.742, 47.9], [5e-4, 0.05])
        self.near([4 / 3 * s**3, 1.2 * s], [0.544, 0.890], 5e-4)
        self.near(sf.separated_drag(), 1.088, 5e-4)
        self.near(sf.separated_drag() - 1.2 * s, 0.20, 0.005)
        face_sum = sf.coefficients(sf.loads_for(512, "separated")[0])[0]
        self.near(face_sum, 1.088, 1e-3)
        self.near(np.degrees(np.arcsin(0.5)), 30, 1e-9)

    def test_separated_cp_rejects_impossible_pressure(self):
        for bad in (1.5, -3.5):
            with self.assertRaises(ValueError):
                sf.separated_cp(np.array([0.0]), bad)

    def test_missing_face(self):
        gauge = sf.drag_without_face(36)[1]
        absolute = sf.drag_without_face(36, sf.ATMOSPHERE)[1]
        self.near([gauge.min(), gauge.max()], [0.98, 1.15], 0.005)
        self.near([absolute.min(), absolute.max()], [-3.4, 5.4], 0.05)
        self.near(sf.ATMOSPHERE / 2000, 50, 1)

    def test_exercises(self):
        # 1
        self.near(9810 * 1.5 * 3 / 1e3, 44.1, 0.05)
        self.near(3 + 1 / 9, 3.11, 0.005)
        # 2
        oil = 0.5 * 850 * 9.81 * 4 * 3 / 1e3
        self.near([oil, 180 + oil], [50.0, 230], 0.1)
        self.near((180 + oil * 2 / 3) / (180 + oil), 0.928, 5e-4)
        self.near(180 / (180 + oil), 0.78, 0.01)
        # 3
        h, v = 9810 * 8 / 1e3, 9810 * 4 * np.pi / 1e3
        self.near([h, v, np.hypot(h, v)], [78.5, 123.3, 146.1], 0.06)
        self.near(np.degrees(np.arctan2(v, h)), 57.5, 0.05)
        # 4
        s = np.sqrt(1.9 / 4)
        self.near([s, 4 / 3 * s**3, 0.9 * s], [0.689, 0.436, 0.620], 6e-4)
        self.near(np.degrees(np.arcsin(s)), 43.6, 0.05)
        self.near(sf.separated_drag(-0.9), 0.873, 5e-4)
        self.near(sf.separated_drag(-0.9) / sf.separated_drag(), 0.8, 0.01)
        # 5
        self.near(-30 + (-0.25 * 500 - 0 * 200), -155, 1e-9)


if __name__ == "__main__":
    unittest.main()
