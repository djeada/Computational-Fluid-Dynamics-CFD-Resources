"""Check the numbers quoted in the note on how airplanes fly."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_flight", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


forces = load("plots/airplane_four_forces")
polar = load("algorithms/airplane_thin_airfoil_and_polar")

W = 1100 * 9.81
S, B, RHO, CD0 = 16.2, 11.0, 1.225, 0.027
AR = B**2 / S
K = 1 / (np.pi * 0.80 * AR)


def level(speed, rho=RHO):
    """Lift and drag coefficient, drag (N), power (kW) and induced share."""
    cl = 2 * W / (rho * speed**2 * S)
    cd = CD0 + K * cl**2
    drag = 0.5 * rho * speed**2 * S * cd
    return cl, cd, drag, drag * speed / 1e3, K * cl**2 / cd


class ForcesTest(unittest.TestCase):
    def test_wing_loading(self):
        self.assertAlmostEqual(W / S, 666, delta=0.5)
        self.assertAlmostEqual(W / S / 101325, 2 / 3 / 100, delta=2e-4)

    def test_climb(self):
        f = forces.climb_forces()
        for key, value in dict(L=10732, W=10791, D=815, T=1943).items():
            self.assertAlmostEqual(f[key], value, delta=0.6)
        self.assertAlmostEqual(f["W"] - f["L"], 59, delta=0.5)
        self.assertAlmostEqual(f["T"] - f["D"], 1128, delta=0.5)
        self.assertAlmostEqual(f["L"] / f["D"], 13.2, delta=0.05)


class LiftTest(unittest.TestCase):
    def test_transit(self):
        xs, ys = polar.naca4_panels("2412")
        nose, tail, x, times = polar.transit_times(xs, ys, np.radians(4))
        np.testing.assert_allclose(tail - nose, [0.83, 1.10], atol=0.005)
        behind = x[int(np.argmin(abs(times - tail[0]))), 1]
        self.assertAlmostEqual(behind, 0.76, delta=0.006)
        half = len(xs) // 2
        step = np.hypot(np.diff(xs), np.diff(ys))
        ratio = step[half:].sum() / step[:half].sum()
        self.assertAlmostEqual(ratio, 1.014, delta=5e-4)
        self.assertAlmostEqual(1.014**2 - 1, 0.03, delta=0.002)

    def test_downwash(self):
        flow = RHO * 55 * np.pi * B**2 / 4
        self.assertAlmostEqual(np.pi * B**2 / 4, 95.0, delta=0.05)
        self.assertAlmostEqual(flow, 6400, delta=5)
        self.assertAlmostEqual(W / flow, 1.7, delta=0.02)
        induced = 2 * W**2 / (np.pi * RHO * 55**2 * B**2)
        self.assertAlmostEqual(induced, 165, delta=0.5)
        self.assertAlmostEqual(induced, 0.5 * flow * (W / flow) ** 2 / 55)
        self.assertAlmostEqual(induced / 0.8, 207, delta=0.5)
        # The momentum picture and the coefficient formula agree.
        cl, _, drag, _, share = level(55)
        self.assertAlmostEqual(share * drag, induced / 0.8, places=6)

    def test_finite_wing_slope(self):
        slope = polar.finite_wing_slope(2 * np.pi, AR, 0.8)
        self.assertAlmostEqual(slope, 4.71, delta=0.005)
        self.assertAlmostEqual(1 - slope / (2 * np.pi), 0.25, delta=0.002)


class PerformanceTest(unittest.TestCase):
    def test_polar(self):
        self.assertAlmostEqual(AR, 7.47, delta=0.005)
        self.assertAlmostEqual(K, 0.0533, delta=5e-5)
        self.assertAlmostEqual(np.sqrt(CD0 / K), 0.712, delta=5e-4)
        best = 1 / (2 * np.sqrt(K * CD0))
        self.assertAlmostEqual(best, 13.2, delta=0.05)
        self.assertAlmostEqual(W / best, 818, delta=0.7)

    def test_speeds(self):
        least_drag = np.sqrt(2 * W / (RHO * S * np.sqrt(CD0 / K)))
        self.assertAlmostEqual(least_drag, 39.1, delta=0.05)
        speeds = np.linspace(25, 80, 55001)
        _, _, drag, power, _ = level(speeds)
        self.assertAlmostEqual(speeds[np.argmin(drag)], least_drag, places=2)
        least_power = speeds[np.argmin(power)]
        self.assertAlmostEqual(least_power, 29.7, delta=0.05)
        self.assertAlmostEqual(least_power / least_drag, 0.76, delta=0.001)
        self.assertAlmostEqual(power.min(), 28.1, delta=0.05)
        # A jet covers most ground per kilogram where V / D is largest.
        jet = speeds[np.argmax(speeds / drag)]
        self.assertAlmostEqual(jet, 51.4, delta=0.05)
        self.assertAlmostEqual(jet / least_drag, 1.32, delta=0.005)
        self.assertAlmostEqual(level(jet)[2] / drag.min(), 1.15, delta=0.006)

    def test_stall_and_turn(self):
        stall = np.sqrt(2 * W / (RHO * S * 1.6))
        self.assertAlmostEqual(stall, 26.1, delta=0.05)
        self.assertAlmostEqual(stall * np.sqrt(2), 36.9, delta=0.05)
        flaps = np.sqrt(2 * W / (RHO * S * 2.1))
        self.assertAlmostEqual(flaps, 22.8, delta=0.05)
        self.assertAlmostEqual(flaps / 0.514, 44, delta=0.5)
        self.assertAlmostEqual(stall / 0.514, 51, delta=0.5)
        self.assertAlmostEqual(1 - 1.6 / 2.1, 0.24, delta=0.003)

    def test_table(self):
        rows = {
            30: (1.208, 0.1048, 936, 28.1, 0.74),
            55: (0.360, 0.0339, 1017, 55.9, 0.20),
            110: (0.090, 0.0274, 3293, 362, 0.016),
        }
        for speed, row in rows.items():
            got = level(speed)
            for value, expected in zip(got, row, strict=True):
                self.assertAlmostEqual(value / expected, 1, delta=0.02)
        self.assertAlmostEqual((30 / 55) ** 2, 0.30, delta=0.003)
        self.assertAlmostEqual(level(30)[2] / level(55)[2], 0.92, delta=0.001)
        self.assertAlmostEqual(level(110)[3] / level(55)[3], 6.5, delta=0.03)
        self.assertAlmostEqual(level(55)[3] / 0.8, 70, delta=0.1)

    def test_climb_and_cruise_angle(self):
        self.assertAlmostEqual(45e3 / W, 4.2, delta=0.04)
        angle = np.degrees(level(55)[0] / 4.71)
        self.assertAlmostEqual(angle, 4.38, delta=0.01)
        self.assertAlmostEqual(angle - 2.08, 2.3, delta=0.01)

    def test_altitude(self):
        cl, cd, drag, power, _ = level(55, 0.909)
        self.assertAlmostEqual(cl, 0.485, delta=6e-4)
        self.assertAlmostEqual(cd, 0.0395, delta=6e-5)
        self.assertAlmostEqual(drag, 880, delta=0.5)
        self.assertAlmostEqual(power, 48.4, delta=0.05)
        self.assertAlmostEqual(1 - power / level(55)[3], 0.13, delta=0.006)
        self.assertAlmostEqual(np.sqrt(2 * W / (0.909 * S * 1.6)), 30.3, delta=0.05)

    def test_glide(self):
        self.assertAlmostEqual(13.2 * 1.5, 19.8)
        self.assertAlmostEqual(np.degrees(np.arctan(1 / 13.2)), 4.3, delta=0.04)
        best = {}
        for speed, sink, ratio, distance in (
            (39.1, 2.97, 9.8, 14.7),
            (42.3, 3.25, 9.9, 14.9),
        ):
            drag = level(speed)[2]
            path = np.arcsin(drag / W)
            self.assertAlmostEqual(speed * np.sin(path), sink, delta=0.006)
            best[speed] = (speed * np.cos(path) - 10) / (speed * np.sin(path))
            self.assertAlmostEqual(best[speed], ratio, delta=0.05)
            self.assertAlmostEqual(best[speed] * 1.5, distance, delta=0.06)
        self.assertAlmostEqual(level(42.3)[2], 829, delta=1)
        self.assertGreater(best[42.3], best[39.1])


if __name__ == "__main__":
    unittest.main()
