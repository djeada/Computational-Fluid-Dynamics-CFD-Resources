"""Numbers quoted in the note on wind loading."""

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


wi = load("plots/fluid_loading_wind_profile")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_profile(self):
        u_star = wi.friction_velocity(35.0, 180.0, 0.3)
        self.near([u_star, wi.log_law(10.0, u_star, 0.3)], [2.24, 19.2], [0.005, 0.05])

    def test_terrains(self):
        p = wi.terrain_profiles(np.array([10.0, 100.0]))
        alpha = [v["power_fit"][0] for v in p.values()]
        self.near(alpha, [0.08, 0.14, 0.20, 0.27], 0.005)
        self.near([v["u"][0] for v in p.values()][::3], [30, 16], 0.3)
        z0 = np.array([0.0002, 0.03, 1.0])
        self.near(1 / np.log(10 / z0), [0.09, 0.17, 0.43], 0.005)
        q = wi.velocity_pressure(np.array([25.0, 50.0])) / 1e3
        self.near(q, [0.38, 1.53], 0.005)

    def test_sea_and_city_come_together(self):
        p = wi.terrain_profiles(np.array([10.0]))
        z0 = list(wi.TERRAINS.values())
        star = [v["u_star"] for v in p.values()]
        mean = [wi.base_shear(a, b) for a, b in zip(z0, star)]
        peak = [wi.base_shear(a, b, peak=True) for a, b in zip(z0, star)]
        self.near(mean[0] / mean[3], 1.70, 0.02)
        self.near(max(peak) / min(peak), 1.05, 0.01)

    def test_hall(self):
        push, suck = wi.net_pressure(0.3), wi.net_pressure(-0.3)
        self.near([push["roof edge"], push["windward wall"]], [-3.45, 0.75], 1e-9)
        self.near(suck["windward wall"], 1.65, 1e-9)
        self.near(3450 / 9.81, 350, 3)

    def test_tower(self):
        t = wi.tower_loads()
        self.near([t["shear"] / 1e6, t["moment"] / 1e6], [3.88, 406], [0.005, 0.5])
        self.near(wi.velocity_pressure(35.0), 750, 0.5)
        full = 750 * 1.3 * 30 * 180 / 1e6
        self.near([full, t["shear"] / 1e6 / full], [5.3, 0.74], [0.05, 0.005])
        self.near(t["moment"] / t["shear"], 105, 0.5)
        self.near(t["sway"] * 1e3, 132, 0.5)
        g = wi.gust_factor()
        self.near(
            [g["I"], g["B"], g["R"], g["g"], g["G"]],
            [0.156, 0.68, 2.04, 3.28, 2.69],
            0.005,
        )
        self.near(1 / np.log(600), 0.156, 5e-4)
        self.near(0.2 * 150 / 35, 0.857, 5e-4)
        self.near(
            [0.2 * wi.gust_spectrum(0.2), wi.admittance(0.2)], [0.125, 0.311], 5e-4
        )
        self.near([1093, 356], [2.69 * 406, 2.69 * 132], 1.1)
        self.near([t["acceleration_rms"], t["acceleration_peak"]], [0.093, 0.31], 0.004)
        self.near(wi.gust_factor(zeta=0.0075)["G"], 3.2, 0.05)
        self.near(wi.gust_factor(with_admittance=False)["G"], 3.8, 0.05)
        self.near(0.2 * 30 / 0.12, 50, 1e-9)

    def test_spectrum_integrates_to_one(self):
        f = np.geomspace(1e-7, 1e4, 60001)
        self.near(np.trapezoid(wi.gust_spectrum(f), f), 1, 2e-3)

    def test_resonant_area(self):
        f = np.linspace(1e-4, 5, 2000001)
        area = np.trapezoid(wi.magnification(f), f)
        self.near(area / (np.pi * 0.2 / (4 * 0.015)), 1, 0.01)

    def test_synthetic_records(self):
        _, still, moving = wi.sway_record()
        self.near([still.max(), moving.max()], [1.78, 2.64], 0.005)
        peaks = [wi.sway_record(dt=0.25, seed=s)[2].max() for s in range(60)]
        self.near([np.mean(peaks), np.std(peaks)], [2.57, 0.23], 0.05)

    def test_exercises(self):
        # 1
        u_star = wi.friction_velocity(30.0, 10.0, 0.3)
        power, log = 30 * 10**0.22, wi.log_law(100.0, u_star, 0.3)
        self.near([power, u_star, log], [49.8, 3.51, 49.7], [0.05, 0.005, 0.06])
        self.near([(power / 30) ** 2, 1 / np.log(10 / 0.3)], [2.75, 0.285], 0.006)
        # 2
        q = wi.velocity_pressure(45.0) / 1e3
        self.near([q, q * 1.3 * 200], [1.24, 322], [0.005, 0.7])
        # 3
        z = np.linspace(0, 100, 400001)
        load = 0.5 * 1.225 * (30 * (z / 10) ** 0.22) ** 2 * 1.3 * 30
        f, m = np.trapezoid(load, z), np.trapezoid(load * z, z)
        self.near([f / 1e6, m / 1e6, m / f], [4.11, 243, 59], [0.005, 0.5, 0.05])
        # 4
        g = wi.gust_factor(zeta=0.04)
        self.near([g["R"], g["G"]], [0.766, 2.23], 0.005)
        self.near(0.306 * np.sqrt(0.375), 0.19, 0.005)
        self.near([1 - g["G"] / 2.693, 1 - np.sqrt(0.375)], [0.17, 0.39], 0.006)
        self.near(2 * g["g"] * g["I"], 1.026, 0.001)
        # 5
        self.near([0.8 * 4 / 0.2, 5 * 4 / 0.2], [16, 100], 1e-9)


if __name__ == "__main__":
    unittest.main()
