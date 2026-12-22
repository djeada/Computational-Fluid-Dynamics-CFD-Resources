"""Check the numbers in the airfoil design note and the airfoil scripts."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_design", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


panel = load("algorithms/airplane_thin_airfoil_and_polar")
profile = load("plots/airfoil_profile")

RAD = np.radians


def solve(code, alpha_deg):
    return panel.solve_panels(*panel.naca4_panels(code), RAD(alpha_deg))


class GeometryTest(unittest.TestCase):
    def test_point_by_hand(self):
        z = 0.02 / 0.4**2 * (2 * 0.4 * 0.3 - 0.3**2)
        slope = 2 * 0.02 / 0.4**2 * (0.4 - 0.3)
        self.assertAlmostEqual(z, 0.0188, delta=6e-5)
        self.assertAlmostEqual(slope, 0.025)
        self.assertAlmostEqual(np.degrees(np.arctan(slope)), 1.43, delta=0.005)
        half = float(profile.thickness_distribution(np.array(0.3), 0.12))
        self.assertAlmostEqual(half, 0.0600, delta=5e-5)
        self.assertAlmostEqual(half / 0.6, 0.1000, delta=5e-5)
        theta = np.arctan(slope)
        upper = 0.3 - half * np.sin(theta), z + half * np.cos(theta)
        lower = 0.3 + half * np.sin(theta), z - half * np.cos(theta)
        np.testing.assert_allclose(upper, (0.2985, 0.0787), atol=6e-5)
        np.testing.assert_allclose(lower, (0.3015, -0.0412), atol=6e-5)

    def test_nose_and_tail(self):
        self.assertAlmostEqual(1.1019 * 0.12**2 * 1500, 23.8, delta=0.05)
        self.assertAlmostEqual(1.1019 * 0.08**2 * 1500, 10.6, delta=0.05)
        gap = 2 * float(profile.thickness_distribution(np.array(1.0), 1.0))
        self.assertAlmostEqual(gap, 0.021, delta=1e-4)

    def test_camber_without_position_is_refused(self):
        # The camber formula divides by the position: 4012 is not a section.
        for module in (panel, profile):
            with self.assertRaises(ValueError):
                module.parse_naca4("4012")
            module.parse_naca4("0012")
        with self.assertRaises(ValueError):
            panel.naca4_panels("2400")


class PressureTest(unittest.TestCase):
    def test_thin_airfoil_table(self):
        for code, zero, moment, lift in (
            ("0012", 0.0, 0.0, 0.0),
            ("2412", -2.08, -0.053, 0.23),
            ("4412", -4.15, -0.106, 0.46),
        ):
            self.assertAlmostEqual(
                np.degrees(panel.zero_lift_angle(code)), zero, delta=0.006
            )
            cl, cm = panel.thin_airfoil_coefficients(code, 0.0)
            self.assertAlmostEqual(cm, moment, delta=5e-4)
            self.assertAlmostEqual(cl, lift, delta=0.005)

    def test_four_degrees(self):
        s = solve("2412", 4)
        self.assertAlmostEqual(s["cl"], 0.74, delta=0.005)
        self.assertAlmostEqual(s["cp"].min(), -1.4, delta=0.05)
        self.assertAlmostEqual(np.sqrt(2.4), 1.56, delta=0.015)
        self.assertAlmostEqual(s["cm_quarter"], -0.060, delta=5e-4)
        slope = (s["cl"] - solve("2412", 0)["cl"]) / RAD(4)
        self.assertAlmostEqual(slope / (2 * np.pi), 1.10, delta=0.005)
        half = len(s["x"]) // 2
        x = s["x"][:half][::-1]
        lower = s["cp"][:half][::-1]
        upper = np.interp(x, s["x"][half:], s["cp"][half:])
        load_ = lower - upper
        total = np.trapezoid(load_, x)
        front = x < 1 / 3
        share = np.trapezoid(load_[front], x[front]) / total
        self.assertAlmostEqual(share, 0.56, delta=0.01)
        self.assertAlmostEqual(np.trapezoid(-upper, x) / total, 0.8, delta=0.01)

    def test_center_of_pressure(self):
        for alpha, cl, x_cp in ((4, 0.74, 0.33), (0, 0.26, 0.46)):
            s = solve("2412", alpha)
            self.assertAlmostEqual(s["cl"], cl, delta=0.006)
            x = panel.center_of_pressure(s["cl"], s["cm_quarter"])
            self.assertAlmostEqual(x, x_cp, delta=0.005)
        for cl, x_cp in ((1.0, 0.30), (0.5, 0.35), (0.05, 1.25)):
            self.assertAlmostEqual(panel.center_of_pressure(cl, -0.05), x_cp)

    def test_suction_peak(self):
        low, high = solve("2412", 4), solve("2412", 12)
        self.assertAlmostEqual(high["cp"].min(), -8.2, delta=0.05)
        self.assertAlmostEqual(high["cl"] / low["cl"], 2.3, delta=0.02)
        self.assertAlmostEqual(np.sqrt(1 + 8.2), 3, delta=0.04)
        speed = 55 * np.sqrt(1 + 8.2)
        self.assertAlmostEqual(speed, 167, delta=0.5)
        self.assertAlmostEqual(speed / 340, 0.49, delta=0.003)
        self.assertAlmostEqual(55 / 340, 0.16, delta=0.003)
        lift = 0.5 * 1.225 * 55**2 * 16.2 * 4.71 * RAD(14.08)
        self.assertAlmostEqual(lift / (1100 * 9.81), 3, delta=0.25)

    def test_velocity_field_matches_the_panels(self):
        xs, ys = panel.naca4_panels("2412")
        s = panel.solve_panels(xs, ys, RAD(4))
        # Circulation around a large square, against the lift of the pressures.
        n = 400
        side = np.linspace(-3, 3, n)
        x = np.r_[side, np.full(n, 3.0), side[::-1], np.full(n, -3.0)]
        y = np.r_[np.full(n, -3.0), side, np.full(n, 3.0), side[::-1]]
        u, v = panel.velocity_field(xs, ys, s, RAD(4), x, y)
        gamma = -np.trapezoid(u, x) - np.trapezoid(v, y)
        self.assertAlmostEqual(2 * gamma, s["cl_kj"], delta=2e-3)


class DragTest(unittest.TestCase):
    def test_thickness_table(self):
        drag = {}
        for code, cd, peak in (
            ("2408", 0.0072, -7.0),
            ("2412", 0.0077, -4.0),
            ("2418", 0.0082, -2.8),
        ):
            drag[code] = panel.section_drag(code, 4, 3e6)[1]
            self.assertAlmostEqual(drag[code], cd, delta=6e-5)
            self.assertAlmostEqual(solve(code, 8)["cp"].min(), peak, delta=0.05)
        self.assertAlmostEqual(drag["2418"] / drag["2412"], 1.06, delta=0.005)
        self.assertAlmostEqual(drag["2408"] / drag["2412"], 0.94, delta=0.005)
        self.assertAlmostEqual((18 / 12) ** 2, 2.25)
        self.assertAlmostEqual((8 / 12) ** 2, 0.44, delta=0.005)

    def test_boundary_layer_on_a_flat_plate(self):
        s = np.linspace(0, 1, 400)
        laminar = panel.boundary_layer(s, s, np.ones_like(s), 1e5)
        # Blasius: drag of one side 1.328 / sqrt(Re); Thwaites is 1% off.
        self.assertAlmostEqual(laminar["cd"] / (1.328 / 1e5**0.5), 1, delta=0.02)

    def test_drag_against_wind_tunnel(self):
        # NACA 0012 tripped at 5%, Re = 6e6: Ladson, NASA TM 4074 (1988).
        for alpha, low, high in ((0, 0.0078, 0.0083), (8, 0.0100, 0.0110)):
            cd = panel.section_drag("0012", alpha, 6e6, trip=0.05)[1]
            self.assertTrue(low < cd < high, cd)


class ExerciseTest(unittest.TestCase):
    def test_integral(self):
        m, p = 0.02, 0.4
        tp = np.arccos(1 - 2 * p)
        self.assertAlmostEqual(tp, 1.3694, delta=5e-5)
        front = (
            2
            * m
            / p**2
            * (
                (p - 0.5) * (np.sin(tp) - tp)
                + 0.5 * (tp / 2 + np.sin(2 * tp) / 4 - np.sin(tp))
            )
        )
        rear = (
            2
            * m
            / (1 - p) ** 2
            * (
                (p - 0.5) * (tp - np.pi - np.sin(tp))
                + 0.5 * ((np.pi - tp) / 2 - np.sin(2 * tp) / 4 + np.sin(tp))
            )
        )
        self.assertAlmostEqual(front, -0.01490, delta=5e-6)
        self.assertAlmostEqual(rear, 0.12879, delta=6e-6)
        zero = -(front + rear) / np.pi
        self.assertAlmostEqual(zero, -0.03625, delta=1e-5)
        self.assertAlmostEqual(zero, panel.zero_lift_angle("2412"), places=6)

    def test_lift_estimates(self):
        for angle, lift in ((4, 0.44), (6.08, 0.67), (18.08, 1.98)):
            self.assertAlmostEqual(2 * np.pi * RAD(angle), lift, delta=0.006)


if __name__ == "__main__":
    unittest.main()
