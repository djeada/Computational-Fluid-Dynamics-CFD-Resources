"""Every number quoted in the note on POD-Galerkin projection."""

import importlib.util
import sys
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    """Import a script once per process, so that long simulations are shared."""
    key = "note_" + name.replace("/", "_")
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, SCRIPTS / name / "main.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[key] = module
        spec.loader.exec_module(module)
    return sys.modules[key]


def convection(n):
    """Coefficients of -(u u_x) for u = sum a_j sin(j x), in the first n sines."""
    q = np.zeros((n, n, n))
    for j in range(1, n + 1):
        for k in range(1, n + 1):
            if j + k <= n:
                q[j + k - 1, j - 1, k - 1] -= k / 2
            if j != k:
                q[abs(j - k) - 1, j - 1, k - 1] -= k / 2 * np.sign(j - k)
    return q


def energy(n, times, nu=0.02, extra=0.0):
    from scipy.integrate import solve_ivp

    q = convection(n)
    decay = -nu * np.arange(1, n + 1) ** 2.0
    decay[-1] -= extra * n**2
    start = np.eye(n)[0]
    a = solve_ivp(
        lambda _, a: decay * a + (q @ a) @ a,
        (0, times[-1]),
        start,
        t_eval=times,
        method="LSODA",
        rtol=1e-8,
        atol=1e-10,
    ).y
    return np.sum(a**2, axis=0) / 2


class SineTests(unittest.TestCase):
    def test_coefficients(self):
        q = convection(4)
        total = q + q.transpose(0, 2, 1)
        self.assertEqual(total[0, 0, 1], 0.5)  # a1 a2 in da1/dt
        self.assertEqual(q[1, 0, 0], -0.5)  # a1^2 in da2/dt
        self.assertEqual(total[2, 0, 1], -1.5)  # a1 a2 in da3/dt
        self.assertEqual(q[3, 1, 1], -1)  # a2^2 in da4/dt
        self.assertEqual(total[0, 1, 2], 0.5)
        self.assertEqual(total[1, 0, 2], 1)
        a = np.array([1, 0.5, -0.3, 0.2])
        self.assertAlmostEqual(a @ ((q @ a) @ a), 0)

    def test_energy_table(self):
        t = np.array([0, 1, 2, 4.0])
        table = {
            100: [0.500, 0.472, 0.313, 0.121],
            2: [0.500, 0.476, 0.438, 0.339],
            4: [0.500, 0.474, 0.399, 0.232],
            8: [0.500, 0.472, 0.348, 0.141],
        }
        for n, row in table.items():
            np.testing.assert_allclose(energy(n, t), row, atol=6e-4)
        self.assertAlmostEqual(0.339 / 0.121, 2.8, places=1)
        self.assertAlmostEqual(energy(2, t, extra=0.1)[-1], 0.162, places=3)


class BurgersTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = load("algorithms/pod_galerkin_burgers")
        s = cls.s
        cls.grid = s.Grid(s.N_POINTS)
        steps = round(s.T_END / s.DT)
        cls.u0 = s.initial_condition(cls.grid)
        cls.fom = s.solve_fom(
            cls.u0, cls.grid, s.NU_TRAIN, s.DT, steps, s.SNAPSHOT_EVERY
        )
        cls.n_train = round(s.T_TRAIN / s.DT) // s.SNAPSHOT_EVERY + 1
        cls.pod = s.compute_pod(cls.fom[:, : cls.n_train])
        cls.steps = steps

    def reduced(self, r):
        s = self.s
        ops = s.build_rom(self.pod.mean, self.pod.modes[:, :r], self.grid)
        a = s.solve_rom(ops, self.u0, s.NU_TRAIN, s.DT, self.steps, s.SNAPSHOT_EVERY)
        return s.reconstruct(ops, a)

    def best(self, field, r):
        v = self.pod.modes[:, :r]
        return self.pod.mean + v @ (v.T @ (field - self.pod.mean))

    def test_training_window(self):
        for r, error in ((2, 0.16), (5, 0.038), (10, 0.0034)):
            e = self.s.relative_errors(self.reduced(r), self.fom)[: self.n_train]
            self.assertAlmostEqual(self.s.window_error(e) / error, 1, delta=0.01)

    def test_later_window(self):
        e = self.s.relative_errors(self.reduced(20), self.fom)
        b = self.s.relative_errors(self.best(self.fom, 20), self.fom)
        later = slice(self.n_train, None)
        self.assertAlmostEqual(self.s.window_error(e[later]), 0.35, delta=5e-3)
        self.assertAlmostEqual(self.s.window_error(b[later]), 0.34, delta=5e-3)
        self.assertLess(100 * e[self.n_train - 1], 0.01)
        self.assertGreater(e[-1], 0.6)

    def test_front_positions(self):
        x = self.grid.x
        for column, place in ((self.n_train - 1, 0.55), (-1, 0.65)):
            front = x[np.argmin(np.gradient(self.fom[:, column], x))]
            self.assertAlmostEqual(front, place, delta=0.03)

    def test_new_viscosity(self):
        s = self.s
        steps = round(s.T_TRAIN / s.DT)
        field = s.solve_fom(self.u0, self.grid, s.NU_TEST, s.DT, steps, 10)
        error = s.window_error(s.relative_errors(self.best(field, 30), field))
        self.assertAlmostEqual(100 * error, 0.7, delta=0.06)


class WakeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.wake = load("algorithms/cylinder_wake_modes")
        cls.data = cls.wake.simulate()
        cls.pod = cls.wake.weighted_pod(
            cls.data.velocity[:, -cls.wake.N_CYCLE :], cls.data.double_weights
        )
        cls.model = cls.wake.mean_field(cls.data, cls.pod)

    def test_transient_is_outside_the_modes(self):
        w, k = self.data.double_weights, np.argmin(np.abs(self.data.times - 60))
        q = self.data.velocity[:, k] - self.pod.mean[:, 0]
        for r in (2, 8):
            v = self.pod.modes[:, :r]
            rest = q - v @ (v.T @ (w * q))
            self.assertAlmostEqual(
                np.sqrt(np.sum(w * rest**2) / np.sum(w * q**2)), 0.99, places=2
            )

    def test_coefficients(self):
        m = self.model
        for value, quoted in (
            (m.sigma, 0.121),
            (m.omega, 0.721),
            (m.beta, 0.0562),
            (m.gamma, 0.142),
            (m.kappa, 0.133),
            (m.sigma_shift, 0.212),
        ):
            self.assertAlmostEqual(value / quoted, 1, delta=5e-3)
        amplitude = np.sqrt(0.121 * 0.212 / (0.0562 * 0.133))
        self.assertAlmostEqual(amplitude, 1.85, places=2)
        shift = m.a[2, -self.wake.N_CYCLE :].mean()
        self.assertAlmostEqual(shift, 2.16, places=2)
        self.assertAlmostEqual(m.omega / (2 * np.pi), 0.115, places=3)
        final = (m.omega + m.gamma * shift) / (2 * np.pi)
        self.assertAlmostEqual(final, 0.163, places=3)

    def test_overshoot(self):
        start = np.searchsorted(self.data.times, self.wake.LINEAR_WINDOW[0])
        a = self.wake.integrate_mean_field(self.model, self.model.a[:, start], 130)[1]
        size = np.hypot(a[0], a[1])
        self.assertAlmostEqual(size.max(), 2.08, places=2)
        self.assertAlmostEqual(size[-1], 1.85, places=2)


class ExerciseTests(unittest.TestCase):
    def test_linear_system(self):
        from scipy.linalg import expm

        a = np.array([[-2.0, 1, 0], [1, -2, 1], [0, 1, -2]])
        exact = expm(a) @ [1, 2, 1]
        np.testing.assert_allclose(exact, [0.6651, 0.9599, 0.6651], atol=6e-5)
        reduced = 4 / 3 * np.exp(-2 / 3)
        self.assertAlmostEqual(reduced, 0.6846, places=4)
        error = np.linalg.norm(exact - reduced)
        self.assertAlmostEqual(error, 0.277, places=3)
        self.assertAlmostEqual(error / np.linalg.norm(exact), 0.21, places=2)

    def test_landau(self):
        self.assertAlmostEqual(np.sqrt(0.05 / 0.02), 1.58, places=2)


if __name__ == "__main__":
    unittest.main()
