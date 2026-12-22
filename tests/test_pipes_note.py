"""The Moody chart, the pipe profiles and every number quoted in the pipe note."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "pipes_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


from scipy.integrate import quad  # noqa: E402

moody = load("algorithms/moody_chart")
profiles = load("plots/laminar_vs_turbulent_pipe")
shear = load("plots/wall_shear_pipe_cross_section")
RHO, MU = 998.0, 1.002e-3


class ScriptTests(unittest.TestCase):
    def test_colebrook_residual(self):
        for re in (4e3, 1e5, 1e8):
            for eps in (0, 1e-4, 1e-2):
                f = float(moody.colebrook(re, eps))
                right = -2 * np.log10(eps / 3.7 + 2.51 / (re * np.sqrt(f)))
                self.assertAlmostEqual(1 / np.sqrt(f), right, places=10)
                self.assertAlmostEqual(moody.haaland(re, eps) / f, 1, delta=0.02)
        self.assertTrue(np.isnan(moody.friction_factor(3000.0)))

    def test_profiles_carry_the_same_flow(self):
        for name in ("laminar", "turbulent"):
            profile = getattr(profiles, f"{name}_profile")
            peak = 1 / profiles.MEAN_TO_MAX[name]
            for s in (0.5, 1.0):
                flow = quad(lambda r: 2 * r * profile(r, 1.0, peak), 0, s)[0]
                self.assertAlmostEqual(flow, profiles.flow_share(s, name), places=6)
            self.assertAlmostEqual(float(profiles.flow_share(1.0, name)), 1)

    def test_figure_compares_equal_flow_rates(self):
        # The old figure had one panel each, with the same centreline speed instead.
        figure = profiles.plot_laminar_vs_turbulent()
        curves = [line.get_data() for line in figure.axes[0].lines]
        curves = [(u, r) for u, r in curves if len(r) > 10]
        self.assertEqual(len(curves), 2)
        for u, r in curves:
            half = r >= 0
            flow = np.trapezoid(2 * r[half] * u[half], r[half])
            self.assertAlmostEqual(flow, 1, delta=2e-3)

    def test_wall_shear_balances_pressure(self):
        slope = shear.poiseuille_velocity(0.01 - 1e-9, 0.01, 1.0) / 1e-9
        self.assertAlmostEqual(0.1 * slope, shear.shear_stress(0.01, 0.01, 1), 4)
        self.assertAlmostEqual(shear.shear_stress(0.01, 0.01, 1.0), 20)


class NoteNumberTests(unittest.TestCase):
    def test_profiles(self):
        self.assertAlmostEqual(2300 * MU / RHO / 0.02, 0.12, places=2)
        self.assertAlmostEqual(float(profiles.flow_share(0.5, "laminar")), 0.44, 2)
        self.assertAlmostEqual(float(profiles.flow_share(0.5, "turbulent")), 0.29, 2)
        self.assertAlmostEqual(1 - (49 / 60) ** 7, 0.76, places=2)
        for re in (4e3, 1e5):
            blasius = 0.316 / re**0.25
            self.assertAlmostEqual(blasius / moody.colebrook(re), 1, delta=0.02)

    def test_pump(self):
        re = RHO * 2 * 0.1 / MU
        self.assertAlmostEqual(re / 1e5, 1.99, places=2)
        f = 0.02
        for expected in (0.01850, 0.01857, 0.01857):
            f = (-2 * np.log10(4.5e-4 / 3.7 + 2.51 / re / np.sqrt(f))) ** -2
            self.assertAlmostEqual(f, expected, places=5)
        drop = f * 1000 * RHO * 2
        self.assertAlmostEqual(drop / 1e3, 37, delta=0.1)
        power = drop * np.pi / 4 * 0.01 * 2
        self.assertAlmostEqual(power, 580, delta=3)
        self.assertAlmostEqual(power / 0.7, 830, delta=3)
        smooth = float(moody.colebrook(re))
        self.assertAlmostEqual(smooth, 0.0157, delta=6e-5)
        self.assertAlmostEqual(1 - smooth / f, 0.16, places=2)
        self.assertAlmostEqual(drop * 0.1 / 400, 9.3, places=1)
        self.assertAlmostEqual(10 / f, 540, delta=2)
        wider = float(moody.pumping_power(0.0157, 0.125)) * 100
        self.assertAlmostEqual(wider, 190, delta=1)
        self.assertAlmostEqual(0.023 * re**0.8 * 7**0.4, 870, delta=3)
        self.assertAlmostEqual(RHO * 1300 * 2 / 1e6, 2.6, places=1)
        self.assertAlmostEqual(RHO * 1300 * 2 / drop, 70, delta=0.5)

    def test_exercises(self):
        self.assertAlmostEqual(64 / 90 * 500 * 112.5, 40000)
        v = 2.2
        for _ in range(20):
            f = float(moody.colebrook(RHO * v * 0.025 / MU))
            v = np.sqrt(98.1 / (3.3 + 800 * f))
        self.assertAlmostEqual(f, 0.0204, places=4)
        self.assertAlmostEqual(v, 2.24, places=2)
        self.assertAlmostEqual(v * np.pi / 4 * 0.025**2 * 1e3, 1.10, places=2)
        self.assertAlmostEqual(np.sqrt(98.1), 9.9, places=1)
        self.assertAlmostEqual((38 / 52) ** 5, 0.208, places=3)
        speed = 6e-3 / (np.pi / 4 * 0.038**2)
        hose = 0.02 * 60 / 0.038 * RHO / 2 * speed**2 / 1e3
        self.assertAlmostEqual(hose, 441, delta=1)
        self.assertAlmostEqual(hose * 0.208, 92, delta=0.5)
        duct = float(moody.colebrook(5 * 0.4 / 1.5e-5))
        self.assertAlmostEqual(duct, 0.0170, places=4)
        self.assertAlmostEqual(duct * 75 * 15 * 0.9 / 0.6, 29, delta=0.5)


if __name__ == "__main__":
    unittest.main()
