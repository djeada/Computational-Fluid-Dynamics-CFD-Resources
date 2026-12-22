"""The model spectrum and every number quoted in the energy-cascade note."""

import importlib.util
import unittest
from math import log10, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    spec = importlib.util.spec_from_file_location(path.replace("/", "_"), ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


spectrum = load("plots/turbulence_model_spectrum/main.py")
channel = load("algorithms/turbulent_channel_closures/main.py")


def kolmogorov(nu, eps):
    return (nu**3 / eps) ** 0.25, (nu * eps) ** 0.25, sqrt(nu / eps)


class SpectrumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = {r: spectrum.ModelSpectrum(r) for r in (40, 200, 1000, 10000)}

    def test_energy_and_dissipation(self):
        for s in self.s.values():
            self.assertAlmostEqual(s.integral(s.E), 1, places=8)
            self.assertAlmostEqual(s.integral(2 * s.nu * s.kappa**2 * s.E), 1, places=8)

    def test_limits_given_by_pope(self):
        s = self.s[10000]
        self.assertAlmostEqual(s.c_l, 6.78, delta=0.05)
        self.assertAlmostEqual(s.c_eta, 0.40, places=2)
        self.assertAlmostEqual(s.integral_scale(), 0.43, places=2)
        points, _ = spectrum.dns_cost(s)
        self.assertAlmostEqual(points**3 / s.re_l**2.25, 4.4, delta=0.1)

    def test_dissipating_scales(self):
        s = self.s[1000]
        x = s.kappa * s.eta
        self.assertAlmostEqual(x[(s.kappa**2 * s.E).argmax()], 0.26, places=2)
        share = np.interp([0.1, 0.5, 0.9], s.dissipation_share(), x)
        np.testing.assert_allclose(share, [0.10, 0.34, 0.72], atol=5e-3)
        np.testing.assert_allclose(2 * pi / share[[2, 0]], [9, 65], atol=0.5)

    def test_inertial_range(self):
        for r, width in ((40, 2), (200, 19), (1000, 200)):
            self.assertAlmostEqual(self.s[r].compensated_width() / width, 1, delta=0.06)

    def test_cost_table(self):
        rows = ((40, 240, 169, 2300, 11e-3), (200, 6000, 1263, 26000, 52))
        rows += ((1000, 150000, 12836, 291000, 7.1 * 86400),)
        for r, re_l, points, steps, seconds in rows:
            n, m = spectrum.dns_cost(self.s[r])
            self.assertAlmostEqual(self.s[r].re_l, re_l, places=6)
            self.assertAlmostEqual(n, points, delta=0.6)
            self.assertAlmostEqual(m / steps, 1, delta=0.015)
            self.assertAlmostEqual(n**3 * m * 1e-12 / seconds, 1, delta=0.02)


class NoteNumberTests(unittest.TestCase):
    def test_coffee(self):
        eps = 0.1**3 / 0.03
        eta, _, tau = kolmogorov(1e-6, eps)
        self.assertAlmostEqual(eps, 0.033, places=3)
        self.assertAlmostEqual(1e6 * eta, 74, delta=0.5)
        self.assertAlmostEqual(1e3 * tau, 5.5, places=1)
        self.assertAlmostEqual(0.03**2 / 1e-6, 900)

    def test_scale_table(self):
        for re, a, b, c in (
            (1e3, 178, 5.6, 32),
            (1e4, 1000, 10, 100),
            (1e5, 5620, 17.8, 316),
            (1e6, 31600, 31.6, 1000),
        ):
            quoted = np.array([a, b, c])
            np.testing.assert_allclose(re ** np.array([0.75, 0.25, 0.5]), quoted, 0.012)
        self.assertAlmostEqual(18 / 55 * 1.5, 0.49, places=2)

    def test_water_main(self):
        f = brentq(lambda f: 1 / sqrt(f) - 2 * log10(2e5 * sqrt(f)) + 0.8, 5e-3, 0.05)
        eps = f * 8 / 0.2
        eta, u_eta, tau = kolmogorov(1e-6, eps)
        self.assertAlmostEqual(f, 0.0156, places=4)
        self.assertAlmostEqual(eps, 0.63, places=2)
        self.assertAlmostEqual(1e6 * eta, 36, delta=0.5)
        self.assertAlmostEqual(u_eta, 0.028, places=3)
        self.assertAlmostEqual(1e3 * tau, 1.3, places=1)
        np.testing.assert_allclose(1e3 * eta * np.array([9, 65]), [0.3, 2.3], atol=0.03)
        size = 0.2**3 / eps
        self.assertAlmostEqual(1e3 * size, 13, delta=0.3)
        self.assertAlmostEqual(0.2 * size / 1e-6, 2600, delta=50)
        self.assertAlmostEqual(size / eta, 360, delta=2)
        self.assertAlmostEqual(2e5**0.75, 9500, delta=50)
        self.assertAlmostEqual(sqrt(20 * 0.06**2 / (eps * 1e-6) / 3), 200, delta=5)
        self.assertAlmostEqual(5 * (0.1 / (2 * eta)) ** 3 / 1.4e10, 1, delta=0.01)
        # Direct viscous loss of the mean flow, and the local rate halfway to the centre.
        u_tau = 2 * sqrt(f / 8)
        re_tau = u_tau * 0.05 / 1e-6
        y = channel.wall_grid(re_tau, 1500)
        _, nu_t = channel.mixing_length(y, re_tau)
        direct = np.trapezoid(channel.velocity_gradient(y, re_tau, nu_t) ** 2, y)
        self.assertAlmostEqual(direct * u_tau / 2, 0.40, places=2)
        core = 0.5 * u_tau**3 / (0.41 * 0.025)
        self.assertAlmostEqual(core, 0.03, delta=5e-3)
        self.assertAlmostEqual(1e6 * kolmogorov(1e-6, core)[0], 74, delta=0.5)
        self.assertAlmostEqual(eps / core, 19, delta=1)

    def test_exercises(self):
        for eps, eta, tau, passing in (
            (1e-3, 1.36, 0.12, 0.27),
            (1e-2, 0.76, 0.039, 0.15),
        ):
            scales = kolmogorov(1.5e-5, eps)
            self.assertAlmostEqual(1e3 * scales[0], eta, places=2)
            self.assertAlmostEqual(scales[2], tau, delta=5e-3)
            self.assertAlmostEqual(1e3 * scales[0] / 5, passing, places=2)
        eps = (2e-4 * 100 ** (5 / 3) / 0.49) ** 1.5
        self.assertAlmostEqual(eps, 0.82, places=2)
        self.assertAlmostEqual(1000 / (2 * pi), 159, delta=0.5)
        self.assertAlmostEqual(2**2.25, 4.8, places=1)
        self.assertAlmostEqual(10**2.25, 178, delta=0.5)
        self.assertAlmostEqual(1000 / 52.2, 19, delta=0.5)


if __name__ == "__main__":
    unittest.main()
