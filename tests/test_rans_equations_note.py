"""The channel solver and every number quoted in the RANS note."""

import importlib.util
import unittest
from math import exp, log, sqrt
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


channel = load("algorithms/turbulent_channel_closures/main.py")
KAPPA, B = 0.41, 5.2


def spalding(u):
    ku = KAPPA * u
    return u + exp(-KAPPA * B) * (exp(ku) - 1 - ku - ku**2 / 2 - ku**3 / 6)


class ChannelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.re = channel.RE_TAU
        cls.y = channel.wall_grid(cls.re, 1500)
        cls.u, nu_t = channel.mixing_length(cls.y, cls.re)
        cls.g = channel.velocity_gradient(cls.y, cls.re, nu_t)
        cls.turbulent = nu_t * cls.g

    def test_total_stress_and_energy_balance(self):
        np.testing.assert_allclose(
            self.turbulent + self.g, 1 - self.y / self.re, atol=1e-12
        )
        # All the work of the pressure gradient, U_b, is dissipated or produces k.
        loss = np.trapezoid(self.g**2 + self.turbulent * self.g, self.y)
        bulk = channel.bulk_velocity(self.y, self.u)
        self.assertAlmostEqual(loss / bulk, 1, places=4)
        self.assertAlmostEqual(np.trapezoid(self.g**2, self.y) / bulk, 0.48, places=2)

    def test_laminar_limit(self):
        # With no eddies the profile is the parabola u+ = y+ - y+^2 / (2 Re_tau).
        u, nu_t = channel.mixing_length(self.y, self.re, cap=0.0)
        exact = self.y - self.y**2 / (2 * self.re)
        np.testing.assert_allclose(u, exact, atol=5e-3)
        np.testing.assert_array_equal(nu_t, 0)

    def test_undamped_closure_has_the_log_law_slope(self):
        re = 1e6
        y = channel.wall_grid(re, 4000)
        u, _ = channel.mixing_length(y, re, damped=False)
        slope = np.diff(np.interp([1e3, 3e3], y, u))[0] / log(3)
        self.assertAlmostEqual(slope * KAPPA, 1, delta=0.01)

    def test_agreement_with_simulation(self):
        y, u, _, stress, _ = channel.DNS_590.T
        self.assertLess(np.abs(np.interp(y, self.y, self.u) - u).max(), 0.6)
        computed = np.interp(y, self.y, self.turbulent)
        self.assertLess(np.abs(computed - stress).max(), 0.05)
        # The published data obey the exact linear law up to their averaging error.
        total = channel.DNS_590[:, 2] + stress
        np.testing.assert_allclose(total, 1 - y / self.re, atol=1.4e-2)

    def test_production_peak(self):
        production = self.turbulent * self.g
        self.assertAlmostEqual(production.max(), 0.24, places=2)
        self.assertTrue(10 < self.y[production.argmax()] < 12)
        dns = channel.DNS_590[:, 2] * channel.DNS_590[:, 3]
        self.assertAlmostEqual(dns.max(), 0.24, places=2)
        self.assertTrue(10 < channel.DNS_590[dns.argmax(), 0] < 12)

    def test_direct_loss_is_nearly_constant(self):
        for re in (587.19, 5186, 20000):
            y = channel.wall_grid(re, 1500)
            _, nu_t = channel.mixing_length(y, re)
            loss = np.trapezoid(channel.velocity_gradient(y, re, nu_t) ** 2, y)
            self.assertAlmostEqual(loss, 9, delta=0.2)
        self.assertAlmostEqual(9 / 22.6, 0.40, places=2)


class NoteNumberTests(unittest.TestCase):
    def test_log_laws(self):
        for y, difference in ((1e3, 0.01), (1e5, 0.03)):
            lee_moser = log(y) / 0.384 + 4.27
            self.assertAlmostEqual(
                lee_moser / channel.log_law(y) - 1, difference, places=2
            )
        self.assertAlmostEqual(brentq(lambda y: channel.log_law(y) - y, 5, 20), 11.1, 1)
        quoted = ((1, 1.00), (5, 4.88), (10, 8.36), (30, 12.79), (100, 16.26))
        for y, u in quoted:
            self.assertAlmostEqual(
                brentq(lambda s: spalding(s) - y, 0, 30), u, delta=6e-3
            )
        self.assertAlmostEqual(channel.log_law(30), 13.50, places=2)
        self.assertAlmostEqual(channel.log_law(100), 16.43, places=2)

    def test_plate(self):
        nu = 1.5e-5
        re = 20 / nu
        cf = 0.0592 / re**0.2
        tau = 0.6 * 400 * cf
        u_tau = sqrt(tau / 1.2)
        length, delta = nu / u_tau, 0.37 / re**0.2
        self.assertAlmostEqual(cf, 3.53e-3, places=5)
        self.assertAlmostEqual(tau, 0.846, places=3)
        self.assertAlmostEqual(u_tau, 0.840, places=3)
        self.assertAlmostEqual(1e6 * length, 17.9, places=1)
        self.assertAlmostEqual(1e3 * delta, 22, delta=0.1)
        table = 1e3 * length * np.array([1, 30, 100])
        np.testing.assert_allclose(table, [0.018, 0.54, 1.79], atol=5e-3)
        np.testing.assert_allclose(2 * table, [0.036, 1.07, 3.57], atol=5e-3)
        self.assertAlmostEqual(delta / length, 1230, delta=5)
        self.assertAlmostEqual(300 * length / delta, 0.24, places=2)
        eps = u_tau**3 / (KAPPA * 100 * length)
        self.assertAlmostEqual(eps, 810, delta=2)
        self.assertAlmostEqual(1e6 * (nu**3 / eps) ** 0.25, 45, delta=0.5)

    def test_exercises(self):
        u_tau = brentq(lambda s: 15 / s - channel.log_law(5e-3 * s / 1.5e-5), 0.1, 3)
        self.assertAlmostEqual(u_tau, 0.797, places=3)
        self.assertAlmostEqual(5e-3 * u_tau / 1.5e-5, 266, delta=0.5)
        self.assertAlmostEqual(1.2 * u_tau**2, 0.76, places=2)
        self.assertAlmostEqual(sqrt(5186 / 0.384), 116, delta=0.5)
        self.assertAlmostEqual(1 - 2 / sqrt(5186 * 0.384), 0.955, places=3)
        y, _, gradient, stress, _ = channel.DNS_590[10]
        self.assertAlmostEqual(stress, 0.804, places=3)
        self.assertAlmostEqual(stress / gradient, 31.5, places=1)
        self.assertAlmostEqual(KAPPA * y, 39, delta=0.1)
        self.assertAlmostEqual(1 / (KAPPA * y), 0.0257, places=4)
        self.assertAlmostEqual(1 - y / 587.19, 0.84, places=2)


if __name__ == "__main__":
    unittest.main()
