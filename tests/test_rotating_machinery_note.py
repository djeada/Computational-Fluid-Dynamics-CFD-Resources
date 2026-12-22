"""Every number quoted in notes/applied_mechanics/mechanical_systems/rotating_machinery.md."""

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


rotor = load("algorithms/rotor_jeffcott_campbell")
pump = load("plots/hydraulics_pump_system_curve")


class RotatingMachineryNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_midspan_rotor(self):
        inertia = np.pi * 0.025**4 / 64
        k = 48 * 200e9 * inertia / 0.6**3
        w = rotor.midspan_critical_speed()
        self.quoted(
            (inertia * 1e8, 1.917, 1e-3),
            (k / 1e5, 8.52, 0.005),
            (w, 238, 0.5),
            (w * 30 / np.pi, 2276, 1),
            (15 * 9.81 / k * 1e3, 0.173, 5e-4),
            (np.sqrt(9.81 / 0.000173), 238, 0.5),
        )
        s = 3000 / (w * 30 / np.pi)
        amplitude, _ = rotor.unbalance_response(s, 0.02)
        self.quoted(
            (s, 1.32, 0.005),
            (amplitude, 2.35, 0.01),
            (20 * amplitude, 47, 0.5),
            (20 / 0.04, 500, 1e-9),
        )
        self.quoted((rotor.unbalance_response(1.0, 0.05)[0], 10, 1e-9))

    def test_run_up(self):
        for turns, ratio, microns in ((400, 21, 420), (40, 12, 240)):
            peak = rotor.run_up(turns, 0.02)[1].max()
            self.quoted((peak, ratio, 0.5), (20 * peak, microns, 5))
        self.quoted((400 * 2 * np.pi / rotor.midspan_critical_speed(), 10, 0.6))

    def test_overhung_disk(self):
        mass, ip, idd, k = rotor.overhung_rotor()
        low = np.sqrt(
            np.linalg.eigvals(np.linalg.solve(np.diag([mass, idd]), k)).real.min()
        ) / (2 * np.pi)
        forward = rotor.critical_speeds(mass, ip, idd, k) * 30 / np.pi
        self.assertEqual(forward.size, 1)
        self.quoted(
            (low, 53, 0.5),
            (low * 60, 3186, 1),
            (forward[0], 8101, 1),
            (forward[0] / (low * 60), 2.5, 0.05),
        )

    def test_balancing(self):
        before, trial = (
            80 * np.exp(1j * np.radians(30)),
            50 * np.exp(1j * np.radians(120)),
        )
        alpha, mass = rotor.balance(before, trial, 10.0)
        self.quoted(
            (10 * abs(alpha), 94.3, 0.05),
            (abs(alpha), 9.43, 0.005),
            (np.degrees(np.angle(alpha)), 178, 0.5),
            (abs(mass), 8.48, 0.005),
            (np.degrees(np.angle(mass)), 32, 0.5),
        )
        self.quoted(
            (2.5 / 314.16, 0.008, 5e-5),
            (50 * 2.5 / 314.16, 0.40, 0.005),
            (300 * np.pi / 30, 31.4, 0.05),
            (5000 / (0.15 * 31.416**2), 33.8, 0.05),
        )

    def test_impeller(self):
        u, radial, whirl, head = pump.euler_head(0.025)
        self.quoted(
            (u, 22.8, 0.05),
            (radial, 1.77, 0.005),
            (whirl, 19.0, 0.05),
            (head, 44, 0.5),
            (22.78 - 1.768 / np.tan(np.radians(25)), 19.0, 0.05),
        )
        self.quoted((head * 0.85**2, 30, 2))

    def test_pump_and_pipe(self):
        k = pump.system_coefficient()
        q, h = pump.operating_point(1450.0, k)
        self.quoted(
            (k, 23962, 1),
            (1e3 * q, 25, 0.05),
            (h, 30, 0.05),
            (pump.shaft_power(q, h, pump.pump_efficiency(q, 1450.0)) / 1e3, 9.4, 0.05),
        )
        _, throttled, slowed, rpm = pump.flow_reduction(k, np.array([0.7]))
        full = pump.shaft_power(q, h, 0.78)
        scale = 1e3 if throttled[0] > 100 else 1.0
        self.quoted(
            (throttled[0] / scale, 8.5, 0.05),
            (slowed[0] / scale, 5.0, 0.05),
            (rpm[0], 1197, 0.5),
            (0.7**3, 0.34, 0.005),
            (slowed[0] / scale / full * 1e3, 0.53, 0.005),
        )
        self.quoted((1450 * np.sqrt(15 / 40), 890, 3))
        omega = 1450 * np.pi / 30
        self.quoted(
            (omega, 152, 0.5),
            (9.81 * 30, 294, 0.5),
            (omega * np.sqrt(0.025) / 294.3**0.75, 0.34, 0.005),
        )

    def test_suction_head(self):
        for (_, rho, pv), offered in zip(pump.WATER, (6.1, 1.7)):
            self.quoted((pump.npsh_available(0.025, rho, pv), offered, 0.05))
        self.quoted(
            (pump.npsh_required(0.025), 3.0, 0.005), (pump.WATER[1][2] / 1e3, 47, 0.5)
        )

    def test_exercises(self):
        w = 1 / np.sqrt(1 / 238.4**2 + 1 / 600**2)
        self.quoted((w, 221.5, 0.1), (w * 30 / np.pi, 2115, 1))
        x, y = (
            0.20 + 0.18 * np.cos(np.radians(210)),
            0.24 + 0.18 * np.sin(np.radians(210)),
        )
        self.quoted(
            (x, 0.0441, 5e-5),
            (y, 0.150, 5e-4),
            (np.hypot(x, y), 0.156, 5e-4),
            (np.degrees(np.arctan2(y, x)), 73.6, 0.05),
            (73.6 + 180, 253.6, 1e-9),
        )
        q, h = pump.operating_point(1750.0, pump.system_coefficient())
        self.quoted(
            (1750 / 1450, 1.207, 5e-4),
            (40 * 1.207**2, 58.3, 0.05),
            (1e3 * q, 32.9, 0.05),
            (h, 41, 0.5),
        )
        need, have = (
            pump.npsh_required(q, 1750.0),
            pump.npsh_available(q, *pump.WATER[0][1:]),
        )
        self.quoted(
            (need, 4.8, 0.05),
            (have, 5.4, 0.05),
            (have - need, 0.6, 0.05),
            (6.11 - 3.0, 3.1, 0.05),
        )
        self.quoted(
            (1600 * q**2, 1.7, 0.05), ((101325 - 2339) / (998.2 * 9.81), 10.1, 0.05)
        )
        self.quoted((22.78**2 / 9.81, 53, 0.5), (22.78**2 / 9.81 / 44.1, 1.2, 0.01))

    def test_condition_for_forward_whirl(self):
        mass, ip, idd, k = rotor.overhung_rotor()
        a, b, c = (
            mass * (idd - ip),
            -(mass * k[1][1] + (idd - ip) * k[0][0]),
            np.linalg.det(k),
        )
        squares = np.roots([a, b, c])
        self.assertEqual(int(np.sum(squares > 0)), 1)
        self.quoted((np.sqrt(squares.max()) * 30 / np.pi, 8101, 1))


if __name__ == "__main__":
    unittest.main()
