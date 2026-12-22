"""Numbers quoted in the note on trusses and frames, and the mechanism check."""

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


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def member(self, nodes, members, forces, p, q):
        ids = {int(np.flatnonzero((nodes == x).all(axis=1))[0]) for x in (p, q)}
        e = next(k for k, m in enumerate(members) if set(map(int, m)) == ids)
        return forces[e] / 1e3

    def test_triangle(self):
        forces, reactions = truss.method_of_joints(*truss.triangle_truss())
        self.near(forces / 1e3, [9, 12, -15], 1e-9)
        self.near(reactions / 1e3, [-12, -9, 9], 1e-9)

    def test_section(self):
        nodes, members, supports, loads = truss.bridge_truss()
        forces, _ = truss.method_of_joints(nodes, members, supports, loads)
        self.assertEqual((len(nodes), len(members)), (10, 17))
        cut = [((4, 3), (8, 3)), ((4, 0), (8, 0)), ((4, 3), (8, 0))]
        n = [self.member(nodes, members, forces, *c) for c in cut]
        self.near(n, [-32, 16, 20], 1e-9)
        moved = np.roll(loads, -1, axis=0)  # the load at x = 4 m
        forces, _ = truss.method_of_joints(nodes, members, supports, moved)
        n = [self.member(nodes, members, forces, *c) for c in cut]
        self.near(n, [-16, 24, -10], 1e-9)

    def test_missing_diagonal(self):
        nodes, members, supports, loads = truss.bridge_truss()
        find = [set(map(int, m)) for m in members]
        at = lambda p: int(np.flatnonzero((nodes == p).all(axis=1))[0])  # noqa: E731
        first = find.index({at((0, 3)), at((4, 0))})
        changed = members.copy()
        changed[first] = [at((8, 3)), at((12, 0))]
        self.assertEqual(truss.classify_truss(nodes, changed, supports)[1], 1)
        self.assertIsNotNone(truss.mechanism_motion(nodes, changed, supports))
        # The stiffness matrix is singular: the solver must not return numbers.
        with self.assertRaises(ValueError):
            truss.direct_stiffness(nodes, changed, supports, loads)

    def test_square(self):
        nodes = np.array([[0, 0], [3, 0], [3, 3], [0, 3.0]])
        members = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
        supports = {0: (True, True), 1: (False, True)}
        motion = truss.mechanism_motion(nodes, members, supports)
        for i, j in members:  # no bar changes its length
            self.near((motion[j] - motion[i]) @ (nodes[j] - nodes[i]), 0, 1e-12)
        braced = np.vstack([members, [[0, 2]]])
        self.assertIsNone(truss.mechanism_motion(nodes, braced, supports))

    def test_tripod(self):
        legs = np.array([[2, 0, -3], [-1, 3**0.5, -3], [-1, -(3**0.5), -3]]) / 13**0.5
        n = np.linalg.solve(legs.T, [-3, 0, 12])
        self.near(n, [-8.41, -3.00, -3.00], 6e-3)
        self.near(np.linalg.solve(legs.T, [-8, 0, 12])[1], 0, 1e-12)

    def test_frame_and_pliers(self):
        s = 6 * 3 / 1.2
        self.near([s, -0.8 * s, 6 - 0.6 * s], [15, -12, -3], 1e-9)
        self.near([100 * 90 / 20, 550], [450, 550], 1e-9)

    def test_roof(self):
        for rise, rafter, tie in ((2, -27.0, 22.5), (1, -47.4, 45)):
            length = np.hypot(3, rise)
            n = -15 * length / rise
            self.near([n, -n * 3 / length], [rafter, tie], 0.05)


if __name__ == "__main__":
    unittest.main()
