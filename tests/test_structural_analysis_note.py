"""Numbers quoted in the note on structural analysis."""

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


truss = load("algorithms/statics_truss_solver")
sup = load("plots/statics_support_reactions")
cab = load("plots/statics_cable_force_polygon")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_floor_beam(self):
        self.near([5 * 3, 15 * 3, 15 * 36 / 8], [15, 45, 67.5], 1e-9)

    def test_propped_cantilever(self):
        self.near(10 * 6**4 / (8 * 12000), 0.135, 1e-9)
        self.near(sup.propped_cantilever(), [22.5, 45], 1e-9)
        self.near(sup.propped_cantilever(0.01), [20.8, 55], 0.05)
        self.near(sup.propped_cantilever(0.03)[1], 75, 1e-9)
        self.near(sup.propped_cantilever(0.135), [0, 180], 1e-9)
        self.near(10 / 45, 0.22, 5e-3)
        x = np.linspace(0, 6, 6001)
        load = 10 * x**2 * (216 - 24 * x + x**2) / (24 * 12000)
        y = load - 22.5 * x**2 * (18 - x) / (6 * 12000)
        self.near([1e3 * y.max(), y[-1]], [6, 0], [0.2, 1e-12])

    def test_warm_bar(self):
        self.near(200e9 * 12e-6 * 30 / 1e6, 72, 1e-9)

    def three_bars(self, factor=1.0):
        nodes = np.array([[0, 0], [0, 2], [-2, 2], [2, 2.0]])
        members = np.array([[0, 1], [0, 2], [0, 3]])
        supports = {k: (True, True) for k in (1, 2, 3)}
        loads = np.zeros((4, 2))
        loads[0, 1] = -100e3
        ea = 4e8 * np.array([factor, 1, 1])
        disp, forces, _ = truss.direct_stiffness(nodes, members, supports, loads, ea=ea)
        return -1e3 * disp[0, 1], forces / 1e3

    def test_three_bars(self):
        sink, forces = self.three_bars()
        self.near(sink, 0.293, 5e-4)
        self.near(forces, [58.6, 29.3, 29.3], 0.05)
        _, forces = self.three_bars(2.0)
        self.near(forces, [73.9, 18.5, 18.5], 0.05)
        self.near([58.6 / 2, 73.9 / 4], [29.3, 18.5], 0.05)

    def test_bridge(self):
        t = truss.pratt_truss()
        ea = truss.YOUNG_MODULUS * truss.MEMBER_AREA
        self.near(ea, 400e6, 1)
        forces, _ = truss.method_of_joints(*t)
        disp, stiff, _ = truss.direct_stiffness(*t, ea=ea)
        self.near(forces, stiff, 1e-8)
        self.near(-1e3 * disp[3, 1], 7.759, 5e-4)
        delta = truss.unit_load_deflection(*t, joint=3, direction=1, ea=ea)
        self.near(delta, disp[3, 1], 1e-12)
        self.near(np.abs(forces[19:]).max() / 1e3, 70.7, 0.05)
        braced = truss.pratt_truss(cross_braced=True)
        disp, n, _ = truss.direct_stiffness(*braced, ea=ea)
        self.near(-1e3 * disp[3, 1], 5.9, 0.05)
        self.near(np.abs(n[19:]).max() / 1e3, 37.9, 0.05)

    def test_arch_and_cable(self):
        self.near(20 * 1600 / 64, 500, 1e-9)
        self.near(20 * 1600 / 8, 4000, 1e-9)
        x = np.linspace(0, 40, 4001)
        self.near(cab.arch_moment(x), 0, 1e-9)
        half = cab.arch_moment(x, loaded=0.5)
        self.near([half.max(), half.min()], [500, -500], 1e-6)
        self.near([x[half.argmax()], x[half.argmin()]], [10, 30], 1e-9)
        h = 2 * 100**2 / (8 * np.array([10, 5]))
        self.near(h, [250, 500], 1e-9)
        self.near(np.hypot(h, 100), [269, 510], 0.5)

    def test_influence_line(self):
        self.near(sup.influence_moment([4, 8]), [2.4, 0.8], 1e-12)
        self.near(sup.vehicle_moment(8.0), 200, 1e-9)
        moment = sup.vehicle_moment(np.linspace(0, 14, 1401))
        self.near([moment.max(), sup.vehicle_moment(4.0)], 240, 1e-9)
        self.near([5 * 12, 25 * 4 - 40], 60, 1e-9)

    def test_exercises(self):
        self.near([5 / 8 * 120, (120 - 75) / 2, 3 / 8 * 60], [75, 22.5, 22.5], 1e-9)
        nodes = np.array([[0, 0], [4, 0], [4, 3.0]])
        members = np.array([[0, 2], [1, 2]])
        supports = {0: (True, True), 1: (True, True)}
        loads = np.array([[0, 0], [0, 0], [1e4, 0]])
        disp, forces, _ = truss.direct_stiffness(
            nodes, members, supports, loads, ea=2e8
        )
        self.near(1e3 * disp[2], [0.475, -0.1125], 1e-6)
        self.near(forces / 1e3, [12.5, -7.5], 1e-9)
        self.near(40 * 0.36 + 2e2 / 3, 81.1, 0.05)


if __name__ == "__main__":
    unittest.main()
