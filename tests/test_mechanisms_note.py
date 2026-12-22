"""Every number quoted in notes/applied_mechanics/mechanical_systems/mechanisms.md."""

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


mech = load("algorithms/mechanisms_four_bar_linkage")


class MechanismsNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_swing(self):
        out, back, ratio = mech.limit_positions()
        self.quoted(
            (np.degrees(out), 36.9, 0.05),
            (np.degrees(back), 228.2, 0.05),
            (ratio, 1.134, 5e-4),
        )
        self.quoted(
            (np.degrees(back - out), 191.3, 0.05),
            (360 - np.degrees(back - out), 168.7, 0.05),
        )
        theta = np.linspace(0, 2 * np.pi, 3601)
        th3, th4 = mech.solve_position(theta)
        self.quoted((np.degrees(np.ptp(th4)), 54.6, 0.05))
        mu = np.degrees(mech.transmission_angle(th3, th4))
        self.quoted((mu.min(), 45.8, 0.05), (mu.max(), 105.8, 0.05))
        w3, w4 = mech.solve_velocity(theta, th3, th4, 10.0)
        _, a4 = mech.solve_acceleration(theta, th3, th4, 10.0, w3, w4)
        self.quoted(
            (np.abs(w4).max(), 5.9, 0.05),
            (min(w4.max(), -w4.min()), 4.4, 0.05),
            (np.abs(a4).max(), 85, 0.5),
        )

    def test_position_at_ninety_degrees(self):
        k1, k2, k3 = mech.freudenstein_constants(0.04, 0.11, 0.09, 0.12)
        self.quoted(
            (k1, 3, 1e-9),
            (k2, 4 / 3, 1e-9),
            (k3, 5 / 3, 1e-9),
            (-k1 + k3, -4 / 3, 1e-9),
            (k1 + k3, 14 / 3, 1e-9),
        )
        root = min(np.roots([-4 / 3, -2, 14 / 3]), key=lambda x: abs(x - 1.27))
        self.quoted((root, 1.266, 5e-4), (np.degrees(2 * np.arctan(root)), 103.4, 0.05))
        th3, th4 = mech.solve_position(np.pi / 2)
        self.quoted((np.degrees(th4), 103.4, 0.05), (np.degrees(th3), 25.6, 0.05))
        self.quoted(
            (120 + 90 * np.cos(th4), 99.2, 0.05), (90 * np.sin(th4), 87.6, 0.05)
        )
        self.quoted(
            (np.cos(th3), 0.902, 5e-4),
            (np.sin(th4 - th3), 0.977, 1e-3),
            (10 * 40 / 90 * np.cos(th3) / np.sin(th4 - th3), 4.10, 0.005),
        )

    def test_position_with_vanishing_leading_coefficient(self):
        """With links 4, 5, 6, 3 the old formula returned 90 degrees."""
        a, b, c, d = 4.0, 5.0, 6.0, 3.0
        for branch in (-1, 1):
            for theta in np.linspace(0.1, 6.2, 50).tolist() + [np.pi / 2]:
                th3, th4 = mech.solve_position(theta, a, b, c, d, branch)
                if np.isfinite(th4):
                    gap = (
                        a * np.exp(1j * theta)
                        + b * np.exp(1j * th3)
                        - d
                        - c * np.exp(1j * th4)
                    )
                    self.assertLess(abs(gap), 1e-9)
        self.quoted(
            (np.degrees(mech.solve_position(np.pi / 2, a, b, c, d)[1]), 73.74, 0.005)
        )

    def test_long_cranks(self):
        self.quoted((np.degrees(mech.stuck_angle(0.085)), 154, 0.5))
        mu = np.degrees(
            mech.transmission_angle_closed_form(np.array([0, np.pi]), a=0.07)
        )
        self.assertLess(mu[0], 40)
        self.assertGreater(mu[1], 140)

    def test_piston(self):
        omega = 100 * np.pi
        theta = np.linspace(0, 2 * np.pi, 3601)
        exact, two = (
            mech.slider_crank(theta, omega)[2],
            mech.slider_crank_approx(theta, omega)[1],
        )
        self.quoted(
            (0.05 * omega**2, 4935, 0.5),
            (-exact[0], 6169, 0.5),
            (exact[1800], 3701, 0.5),
            (-exact[0] / 9.81, 630, 2),
        )
        self.assertLess(np.abs(exact - two).max(), 41)
        single, four = mech.engine_shaking_force(theta, omega)
        self.quoted(
            (np.abs(single).max() / 1e3, 3.1, 0.05),
            (np.abs(four).max() / 1e3, 2.5, 0.05),
            (4 * 0.5 * 0.25 * 4.935, 2.5, 0.05),
        )

    def test_cams(self):
        omega = 1500 * np.pi / 30
        theta = np.linspace(0, np.pi / 2, 20001)[1:-1]
        for law, speed, acc, value in (
            ("harmonic", 1.571, 4.93, 494),
            ("cycloidal", 2, 6.28, 628),
            ("3-4-5", 1.875, 5.77, 577),
        ):
            s, v, a = mech.cam_motion(theta, law)
            rise = np.pi / 2
            self.quoted(
                (v.max() * rise / 0.01, speed, 0.005),
                (np.abs(a).max() * rise**2 / 0.01, acc, 0.006),
                (np.abs(a).max() * omega**2, value, 1),
            )
        for law, angle in (("harmonic", 16), ("cycloidal", 20)):
            self.quoted(
                (
                    np.degrees(mech.cam_pressure_angle(theta, law, 0.030)).max(),
                    angle,
                    0.5,
                )
            )

    def test_exercises(self):
        span = np.sqrt(110**2 + 90**2 - 2 * 110 * 90 * np.cos(np.radians(40)))
        self.quoted(
            (span, 70.9, 0.05),
            (120 - span, 49.1, 0.05),
            (np.degrees(np.arccos((20200 - 169.1**2) / 19800)), 115, 0.5),
        )
        x, v, a = mech.slider_crank(np.pi / 3, 100 * np.pi)
        self.quoted(
            (v, -15.35, 0.005),
            (a, -1851, 0.5),
            (mech.slider_crank_approx(np.pi / 3, 100 * np.pi)[1], -1851, 0.5),
        )
        self.quoted(
            (0.25 * np.sin(np.pi / 3), 0.2165, 5e-5),
            (np.sqrt(1 - 0.2165**2), 0.9763, 5e-5),
            (0.05 * 314.16 * np.sin(np.pi / 3), 13.60, 0.006),
            (1 + 0.125 / 0.9763, 1.128, 5e-4),
        )

    def test_synthesis(self):
        crank, rocker = np.radians([30, 90, 150]), np.radians([90.32, 103.37, 129.00])
        self.quoted(
            *zip(
                np.degrees(mech.solve_position(crank)[1]),
                (90.32, 103.37, 129.00),
                (0.006,) * 3,
            )
        )
        matrix = np.column_stack([np.cos(rocker), -np.cos(crank), np.ones(3)])
        rhs = np.cos(crank - rocker)
        np.testing.assert_allclose(
            matrix,
            [[-0.0056, -0.8660, 1], [-0.2312, 0, 1], [-0.6293, 0.8660, 1]],
            atol=6e-5,
        )
        np.testing.assert_allclose(rhs, [0.4952, 0.9729, 0.9336], atol=6e-5)
        k1, k2, k3 = np.linalg.solve(matrix, rhs)
        self.quoted((k1, 3.00, 0.005), (k2, 1.333, 1e-3), (k3, 1.666, 1.5e-3))
        a, c = 120 / k1, 120 / k2
        self.quoted(
            (a, 40, 0.1),
            (c, 90, 0.1),
            (np.sqrt(a**2 + c**2 + 120**2 - 2 * a * c * k3), 110, 0.1),
        )


if __name__ == "__main__":
    unittest.main()
