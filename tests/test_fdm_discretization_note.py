"""Every number quoted in notes/numerical/fdm/discretization.md."""

import importlib.util
import unittest
from math import exp, pi
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(folder):
    path = SCRIPTS / folder / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fd = load("algorithms/finite_difference_stencils")
march = load("plots/numerical_vs_exact_solution")
CENTRAL2, CENTRAL4 = fd.explicit((-1, 0, 1)), fd.explicit((-2, -1, 0, 1, 2))
CENTRAL6, COMPACT = fd.explicit(range(-3, 4)), fd.compact_modified_wavenumber


def pade(theta):
    return fd.compact_modified_wavenumber(theta, 0.25, 1.5, 0.0)


def speed(scheme, theta):
    """Phase speed divided by the exact speed."""
    return np.real(scheme(np.array([theta])))[0] / theta


def group_speed(scheme, theta, d=1e-5):
    ends = np.real(scheme(np.array([theta - d, theta + d])))
    return (ends[1] - ends[0]) / (2 * d)


class WeightTests(unittest.TestCase):
    def test_wall_formula(self):
        w = fd.fd_weights((0, 1, 2), 1)
        np.testing.assert_allclose(w, [-1.5, 2, -0.5], atol=1e-12)
        order, constant = fd.truncation_error((0, 1, 2), w, 1)
        self.assertEqual(order, 2)
        self.assertAlmostEqual(constant, -1 / 3)

    def test_stencil_table(self):
        table = [
            (1, (-1, 0, 1), [-1 / 2, 0, 1 / 2], 2, 1 / 6),
            (1, range(-2, 3), [1 / 12, -2 / 3, 0, 2 / 3, -1 / 12], 4, -1 / 30),
            (
                1,
                range(-3, 4),
                [-1 / 60, 3 / 20, -3 / 4, 0, 3 / 4, -3 / 20, 1 / 60],
                6,
                1 / 140,
            ),
            (1, (-2, -1, 0), [1 / 2, -2, 3 / 2], 2, -1 / 3),
            (1, (-2, -1, 0, 1), [1 / 6, -1, 1 / 2, 1 / 3], 3, 1 / 12),
            (2, (-1, 0, 1), [1, -2, 1], 2, 1 / 12),
            (2, range(-2, 3), [-1 / 12, 4 / 3, -5 / 2, 4 / 3, -1 / 12], 4, -1 / 90),
            (2, (0, 1, 2, 3), [2, -5, 4, -1], 2, -11 / 12),
        ]
        for m, offsets, weights, order, constant in table:
            w = fd.fd_weights(tuple(offsets), m)
            np.testing.assert_allclose(w, weights, atol=1e-12)
            got = fd.truncation_error(tuple(offsets), w, m)
            self.assertEqual(got[0], order)
            self.assertAlmostEqual(got[1], constant)


class MarchingTests(unittest.TestCase):
    def test_hand_calculation(self):
        _, u = march.solve_backward_difference(4)
        np.testing.assert_allclose(u[1:], [0.75, 0.5625, 0.4219], atol=5e-5)
        _, u = march.solve_second_order(4)
        np.testing.assert_allclose(u[1:], [0.7165, 0.5089, 0.3598], atol=5.1e-5)

    def test_error_table(self):
        for n, first, second in (
            (3, 5.40e-2, -8.09e-3),
            (12, 1.48e-2, -7.92e-4),
            (48, 3.80e-3, -5.24e-5),
        ):
            got = march.solve_backward_difference(n + 1)[1][-1] - exp(-1)
            self.assertAlmostEqual(got / first, 1, delta=5e-3)
            got = march.solve_second_order(n + 1)[1][-1] - exp(-1)
            self.assertAlmostEqual(got / second, 1, delta=5e-3)

    def test_parasitic_root(self):
        roots = sorted(np.roots([1, 0.5, -1]))
        np.testing.assert_allclose(roots, [-1.2808, 0.7808], atol=5e-5)
        self.assertAlmostEqual(exp(-0.25), 0.7788, places=4)
        self.assertAlmostEqual(min(np.roots([3.5, -4, 1])), 0.37, delta=5e-3)
        _, u = march.solve_central_difference(25, 6.0)
        self.assertGreater(abs(u[-1]), 0.3)
        _, u = march.solve_second_order(25, 6.0)
        self.assertLess(abs(u[-1] - exp(-6)), 1e-3)


class CompactTests(unittest.TestCase):
    def test_errors_on_64_points(self):
        n = 64
        h = 2 * pi / n
        x = h * np.arange(n)
        u, exact = fd.test_function(x), fd.test_derivative(x)
        computed = {
            6.5e-3: fd.periodic_derivative(u, h, (-1, 0, 1)),
            7.6e-5: fd.periodic_derivative(u, h, (-2, -1, 0, 1, 2)),
            1.3e-5: fd.compact_derivative(u, h, 0.25, 1.5, 0.0),
            1.6e-6: fd.periodic_derivative(u, h, range(-3, 4)),
            1.1e-7: fd.compact_derivative(u, h),
        }
        for quoted, du in computed.items():
            error = np.abs(du - exact).max()
            self.assertAlmostEqual(error / quoted, 1, delta=0.02)

    def test_wall_closure_is_third_order(self):
        errors = []
        for h in (0.02, 0.01):
            f, df = (g(1 + h * np.arange(3)) for g in (np.sin, np.cos))
            right = (-5 * f[0] + 4 * f[1] + f[2]) / (2 * h)
            errors.append(abs(df[0] + 2 * df[1] - right))
        self.assertAlmostEqual(np.log2(errors[0] / errors[1]), 3, delta=0.05)


class WaveTests(unittest.TestCase):
    def test_points_per_wavelength(self):
        for scheme, one_percent, one_permille in (
            (CENTRAL2, 25.6, 81.1),
            (CENTRAL4, 8.3, 15.0),
            (CENTRAL6, 5.7, 8.6),
            (COMPACT, 4.0, 5.7),
        ):
            for tolerance, quoted in ((0.01, one_percent), (0.001, one_permille)):
                got = fd.points_per_wavelength(scheme, tolerance)
                self.assertAlmostEqual(got, quoted, delta=0.05)
        self.assertAlmostEqual((81.1 / 15.0) ** 3, 158, delta=0.5)
        self.assertAlmostEqual(100 / 81.1, 1.2, delta=0.05)  # spacing in mm
        self.assertAlmostEqual(100 / 15.0, 6.7, delta=0.05)

    def test_packets(self):
        self.assertAlmostEqual(160 * (1 - group_speed(CENTRAL2, pi / 4)), 47, delta=0.5)
        self.assertAlmostEqual(160 * (1 - group_speed(CENTRAL4, pi / 4)), 9, delta=0.5)
        self.assertAlmostEqual(group_speed(COMPACT, pi / 4), 1, delta=2e-3)
        for scheme in (CENTRAL2, CENTRAL4):
            self.assertAlmostEqual(group_speed(scheme, 2 * pi / 3), -0.5, places=6)
        self.assertAlmostEqual(group_speed(COMPACT, 2 * pi / 3), 0.4375, places=4)

    def test_computed_packet_moves_at_the_group_velocity(self):
        x = np.arange(512)
        for wavelength, centre in ((8, 120 + 113), (3, 40)):
            packet = fd.wave_packet(x, 120, wavelength, 14)
            moved = fd.advect(packet, 160, CENTRAL2)
            centroid = np.sum(x * moved**2) / np.sum(moved**2)
            self.assertAlmostEqual(centroid, centre, delta=2.5)

    def test_damping(self):
        theta = np.array([pi / 4])
        third = np.exp(8 * fd.modified_wavenumber((-2, -1, 0, 1), theta).imag)[0]
        first = np.exp(8 * fd.modified_wavenumber((-1, 0), theta).imag)[0]
        self.assertAlmostEqual(1 - third, 0.20, delta=0.01)
        self.assertAlmostEqual(1 - first, 0.90, delta=0.01)


class ExerciseTests(unittest.TestCase):
    def test_quadratic_steps(self):
        phi, h, values = 1.0, 1 / 3, []
        for _ in range(3):
            phi = (-1 + (1 + 4 * h * phi) ** 0.5) / (2 * h)
            values.append(phi)
        np.testing.assert_allclose(values, [0.7913, 0.6503, 0.5496], atol=5e-5)

    def test_ten_points_per_wavelength(self):
        self.assertAlmostEqual(speed(CENTRAL2, pi / 5), 0.9355, places=4)
        self.assertAlmostEqual(speed(CENTRAL4, pi / 5), 0.9950, places=4)

    def test_four_points_per_wavelength(self):
        for scheme, error in ((CENTRAL4, 0.151), (pade, 0.045), (COMPACT, 0.0097)):
            self.assertAlmostEqual(1 - speed(scheme, pi / 2), error, delta=6e-4)

    def test_downstream_difference(self):
        keff = fd.modified_wavenumber((0, 1), np.array([pi]))[0]
        self.assertAlmostEqual(keff.imag, 2.0)
        self.assertAlmostEqual(exp(2), 7.4, places=1)


if __name__ == "__main__":
    unittest.main()
