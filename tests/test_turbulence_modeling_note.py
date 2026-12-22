"""The transport models and every number quoted in the turbulence-modeling note."""

import importlib.util
import unittest
from math import exp, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    spec = importlib.util.spec_from_file_location(path.replace("/", "_"), ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


channel = load("algorithms/turbulent_channel_closures/main.py")
spectrum = load("plots/turbulence_model_spectrum/main.py")
NU = 1.5e-5


class ClosureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = {re: channel.closures(re) for re, _ in channel.DNS_BULK}

    def test_bulk_velocities(self):
        quoted = [
            [15.70, 18.38, 20.00, 24.10],
            [9.42, 12.06, 13.54, 17.55],
            [15.10, 18.32, 19.92, 24.03],
            [15.90, 18.40, 19.85, 23.85],
            [15.04, 18.12, 19.73, 23.91],
        ]
        rows = [[re_b / re for re, re_b in channel.DNS_BULK]]
        for k in range(4):
            rows.append(
                [channel.bulk_velocity(*self.table[re][k][2:4]) for re in self.table]
            )
        np.testing.assert_allclose(rows, quoted, atol=6e-3)
        ratio = np.array(rows)[2:, 1:] / np.array(rows)[0, 1:]
        self.assertLess(np.abs(ratio - 1).max(), 0.015)
        self.assertLess(np.abs(ratio**-2.0 - 1).max(), 0.03)
        self.assertAlmostEqual((24.10 / 17.55) ** 2, 1.89, places=2)

    def test_deviation_from_simulation(self):
        y_dns, u_dns, gradient, stress, _ = channel.DNS_590.T
        for k, (_, _, y, u, nu_t) in enumerate(channel.closures(channel.RE_TAU)):
            error = np.interp(y_dns, y, u) - u_dns
            if k == 0:
                self.assertTrue(np.all((-7 < error[6:-1]) & (error[6:-1] < -6)))
            else:
                self.assertLess(np.abs(error).max(), 0.8)
                core = np.interp(y_dns[-2], y, nu_t) * gradient[-2] / stress[-2]
                self.assertTrue(0.6 < core < 1.55)

    def test_spalart_allmaras_is_linear_at_the_wall(self):
        re = 20000
        y = channel.wall_grid(re)
        _, nu_t = channel.spalart_allmaras(y, re)
        near = (y > 2) & (y < 100)
        exact = channel.KAPPA * y[near]
        expected = exact**4 / (exact**3 + 7.1**3)
        np.testing.assert_allclose(nu_t[near], expected, rtol=0.03)

    def test_grid_convergence(self):
        for solver in (channel.spalart_allmaras, channel.k_omega):
            bulk = []
            for n in (400, 800):
                y = channel.wall_grid(1000, n)
                bulk.append(channel.bulk_velocity(y, solver(y, 1000)[0]))
            self.assertAlmostEqual(*bulk, delta=0.01)

    def test_implicit_step_solves_a_known_diffusion_problem(self):
        # D phi'' + 1 = 0 with phi(0) = 0 and phi'(1) = 0: phi = (y - y^2 / 2) / D.
        y = channel.wall_grid(1.0, 200, stretch=2.0)
        one = np.ones_like(y)
        phi = channel.implicit_step(y, 0 * y, 2 * one, one, 0 * y, 1e12, fixed=1)
        np.testing.assert_allclose(phi, (y - y**2 / 2) / 2, atol=1e-5)


class NoteNumberTests(unittest.TestCase):
    def test_mixing_length_example(self):
        def closure(y):
            length = 0.41 * y * (1 - exp(-y / 26))
            t = 1 - y / 587.19
            g = 2 * t / (1 + sqrt(1 + 4 * length**2 * t))
            return length, t, g, length**2 * g

        length, t, g, nu_t = closure(30)
        self.assertAlmostEqual(1 - exp(-30 / 26), 0.685, delta=6e-4)
        self.assertAlmostEqual(length, 8.42, places=2)
        self.assertAlmostEqual(t, 0.949, places=3)
        self.assertAlmostEqual(g, 0.109, places=3)
        self.assertAlmostEqual(nu_t, 7.7, places=1)
        y, _, gradient, stress, _ = channel.DNS_590[7]
        self.assertAlmostEqual(stress / gradient, 8.9, delta=0.06)
        self.assertAlmostEqual(closure(y)[3], 8.5, places=1)

    def test_model_constants(self):
        self.assertAlmostEqual(0.1355 / 0.41**2 + 1.622 * 1.5, 3.239, places=3)
        self.assertAlmostEqual(1 / 0.92, 1.09, places=2)
        self.assertAlmostEqual(sqrt(1.3 * 0.3 * 0.48), 0.43, places=2)
        self.assertAlmostEqual(0.41**2 / (0.3 * 0.48), 1.17, places=2)
        for beta, sigma, gamma in ((0.075, 0.5, 0.553), (0.0828, 0.856, 0.440)):
            value = beta / 0.09 - sigma * 0.41**2 / 0.3
            self.assertAlmostEqual(value, gamma, delta=6e-4)
        for row, ratio in ((10, 0.27), (5, 0.14)):
            self.assertAlmostEqual(
                channel.DNS_590[row, 3] / channel.DNS_590[row, 4], ratio, places=2
            )

    def test_les_resolution(self):
        s = spectrum.ModelSpectrum(1000)
        cutoff = s.cutoff_for_energy(0.8)
        width = pi / cutoff
        self.assertAlmostEqual(width / s.integral_scale(), 0.20, places=2)
        self.assertAlmostEqual(width / s.eta, 700, delta=20)
        share = np.interp(cutoff, s.kappa, s.dissipation_share())
        self.assertAlmostEqual(share, 0.002, delta=5e-4)
        self.assertAlmostEqual(10 ** (37 / 14), 440, delta=1)
        self.assertAlmostEqual(10 ** (13 / 7), 72, delta=0.1)

    def test_smagorinsky(self):
        self.assertAlmostEqual((2 / 4.5) ** 0.75 / pi, 0.173, places=3)

        def viscosity(c, width, eps):
            return (c * width) ** (4 / 3) * eps ** (1 / 3)

        self.assertAlmostEqual(viscosity(0.17, 2e-3, 0.63) / 1e-6, 20, delta=0.5)
        self.assertAlmostEqual(viscosity(0.17, 1e-3, 0.63) / 1e-6, 8, delta=0.2)
        air = viscosity(0.173, 1, 1e-2)
        self.assertAlmostEqual(air, 0.021, places=3)
        self.assertAlmostEqual(air / NU, 1400, delta=30)

    def test_inlet_values(self):
        rows = (
            (0.5, 0.014, 0.375, 2.70, 79.9, 313),
            (1.0, 0.01, 1.5, 30.2, 224, 447),
        )
        for u_rms, length, k, eps, omega, ratio in rows:
            energy = 1.5 * u_rms**2
            rate = 0.09**0.75 * energy**1.5 / length
            frequency = rate / (0.09 * energy)
            self.assertAlmostEqual(energy, k)
            self.assertAlmostEqual(rate / eps, 1, delta=3e-3)
            self.assertAlmostEqual(frequency / omega, 1, delta=3e-3)
            self.assertAlmostEqual(energy / frequency / NU, ratio, delta=0.6)

    def test_decay_and_des(self):
        # Integrate the two model equations and compare with the quoted value.
        k, omega, dt = 0.5, 100.0, 1e-5
        for _ in range(50000):
            k, omega = k - dt * 0.09 * k * omega, omega - dt * 0.075 * omega**2
        self.assertAlmostEqual(k, 0.077, delta=5e-4)
        self.assertAlmostEqual(k / 0.5, 0.15, places=2)
        self.assertAlmostEqual(0.65 * 50, 32.5)


if __name__ == "__main__":
    unittest.main()
