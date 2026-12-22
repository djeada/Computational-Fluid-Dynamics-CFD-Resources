"""The residual scripts and every number quoted in the iterative-convergence note."""

import contextlib
import importlib.util
import io
import unittest
from pathlib import Path
from unittest import mock

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(name):
    path = SCRIPTS / name / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mon = load("algorithms/residual_monitoring")
var = load("plots/variation_of_residual")

EXACT = np.array([1.5, 2.0, 1.5])


def sweeps(count):
    """Gauss-Seidel iterates of -u[i-1] + 2 u[i] - u[i+1] = 1 on three points."""
    u, history = np.zeros(5), [np.zeros(3)]
    for _ in range(count):
        for i in (1, 2, 3):
            u[i] = 0.5 * (1 + u[i - 1] + u[i + 1])
        history.append(u[1:4].copy())
    return history


class ScriptTests(unittest.TestCase):
    def test_steps_flag_is_honoured(self):
        # --steps 60 used to run 1000 sweeps without saying so.
        with mock.patch.object(
            mon, "monitored_solve", wraps=mon.monitored_solve
        ) as solve:
            with contextlib.redirect_stdout(io.StringIO()):
                mon.main(["--no-show", "--steps", "60"])
        used = [
            call.kwargs.get("sweeps", mon.MAX_SWEEPS) for call in solve.call_args_list
        ]
        self.assertTrue(used)
        self.assertEqual(max(used), 60)


class NoteNumberTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m = mon.monitored_solve()

    def test_hand_table(self):
        h = sweeps(4)
        np.testing.assert_allclose(h[1], [0.5, 0.75, 0.875])
        np.testing.assert_allclose(h[2], [0.875, 1.375, 1.1875])
        np.testing.assert_allclose(h[3], [1.1875, 1.6875, 1.34375])
        np.testing.assert_allclose(h[4], [1.34375, 1.84375, 1.421875])
        change = [np.max(np.abs(h[k + 1] - h[k])) for k in range(4)]
        error = [np.max(np.abs(EXACT - h[k])) for k in range(1, 5)]
        np.testing.assert_allclose(change, [0.875, 0.625, 0.3125, 0.15625])
        np.testing.assert_allclose(error, [1.25, 0.625, 0.3125, 0.15625])
        u1, u2, u3 = h[3]
        np.testing.assert_allclose(
            [1 - 2 * u1 + u2, 1 + u1 - 2 * u2 + u3, 1 + u2 - 2 * u3],
            [0.3125, 0.15625, 0],
        )
        extrapolated = h[3] + (h[3] - h[2])
        np.testing.assert_allclose(extrapolated[:2], EXACT[:2])

    def test_histories(self):
        m, k = self.m, 1000
        rate = m["error"][k] / m["error"][k - 1]
        self.assertAlmostEqual(rate, 0.9904, places=4)
        self.assertAlmostEqual(rate / (1 - rate), 103, delta=0.5)
        self.assertAlmostEqual(m["error"][k] / m["res_initial"][k], 6.5, delta=0.06)
        self.assertAlmostEqual(m["error"][k] / m["change"][k], 103, delta=0.5)
        x, _, _, _ = mon.setup()
        xx, yy = np.meshgrid(x, x, indexing="ij")
        exact = mon.exact_solution(xx, yy)
        disc = np.linalg.norm(m["phi_h"] - exact) / np.linalg.norm(exact)
        self.assertAlmostEqual(100 * disc, 0.076, places=3)
        first = mon.first_sweep_below(m["error"], disc)
        self.assertAlmostEqual(first, 739, delta=1)
        self.assertAlmostEqual(np.log10(m["res_initial"][first]), -4, delta=0.1)
        q = mon.wall_flux(m["phi_h"], 1 / (mon.N + 1))
        deviation = np.abs(m["flux"] - q) / q
        self.assertEqual(mon.first_sweep_below(deviation, 1e-3), 736)
        k = mon.first_sweep_below(m["res_initial"], 1e-3)
        self.assertAlmostEqual(100 * deviation[k - 1], 0.84, places=2)
        k = mon.first_sweep_below(m["res_initial"], 1e-6)
        self.assertAlmostEqual(m["error"][k - 1] / 1e-6, 6.5, delta=0.1)

    def test_unfinished_profile(self):
        m = self.m
        self.assertAlmostEqual(m["snapshots"][100][16, 16], 0.70, places=2)
        self.assertAlmostEqual(m["phi_h"][16, 16], 1.20, places=2)
        self.assertLess(m["change"][99], 0.01)

    def test_stalls(self):
        single = mon.monitored_solve(dtype=np.float32)
        self.assertAlmostEqual(1e5 * single["res_f"][-1], 1.4, delta=0.1)
        residual, mean = mon.neumann_solve()[:2]
        self.assertAlmostEqual(residual[-1], 0.14, places=2)
        steps = np.diff(mean[-100:])
        self.assertGreater(steps.min(), 0)
        np.testing.assert_allclose(steps, steps.mean(), rtol=1e-3)

    def test_laplace_history(self):
        phi, residuals = var.solve()
        self.assertEqual(len(residuals), 9709)
        rho, estimate = var.error_estimate(residuals)
        self.assertAlmostEqual(rho, 0.99899, places=5)
        self.assertAlmostEqual(rho / (1 - rho), 992, delta=1)
        self.assertAlmostEqual(estimate * 1e6, 1, places=1)

    def test_drag_sequence(self):
        a, b, c = 0.3120, 0.3060, 0.3030
        rho = (c - b) / (b - a)
        self.assertAlmostEqual(rho, 0.5)
        self.assertAlmostEqual(c + rho / (1 - rho) * (c - b), 0.3000)

    def test_exercises(self):
        self.assertAlmostEqual(414e-6 / 6.5e-6, 63, delta=1)
        self.assertAlmostEqual(6640 / 414, 16, delta=0.1)
        self.assertAlmostEqual(1.2 * 1005 * 5, 6030)
        self.assertAlmostEqual(0.012 * 1005 * 293, 3530, delta=5)
        self.assertAlmostEqual(3533.6 / 6030, 0.59, places=2)
        phi, changes = np.ones(4), []
        for _ in range(6):
            old = phi.copy()
            for i in (3, 2, 1):
                phi[i] = (old[i - 1] + old[i] ** 2 / 3) / (1 + 2 * old[i] / 3)
            changes.append(np.sqrt(np.mean((phi - old) ** 2)))
        np.testing.assert_allclose(
            changes, [0.17, 0.099, 0.051, 5.1e-3, 2.6e-5, 4.7e-10], rtol=0.02
        )
        self.assertAlmostEqual(phi[-1], 0.5496, places=4)


if __name__ == "__main__":
    unittest.main()
