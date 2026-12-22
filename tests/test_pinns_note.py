"""Every number quoted in notes/machine_learning/neural_networks/pinns.md."""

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


pinn = load("algorithms/pinn_boundary_layer")


class PinnsNoteTests(unittest.TestCase):
    def test_one_parameter(self):
        def residual(a, x):
            return 0.5 * (-2 * a) - (1 + a * (1 - 2 * x))

        a = np.linspace(-2, 0, 2001)
        loss = residual(a, 0.25) ** 2 + residual(a, 0.75) ** 2
        best = a[np.argmin(loss)]
        self.assertAlmostEqual(best, -0.8, places=3)
        self.assertAlmostEqual(0.5 + best / 4, 0.300, places=3)
        exact = pinn.exact_solution(np.array([0.5]), 0.5)[0]
        self.assertAlmostEqual(exact, 0.269, places=3)
        self.assertAlmostEqual(residual(-1, 0.5), 0)  # Exercise 1
        np.testing.assert_allclose(residual(a, 1.0), -1)

    def test_three_layers(self):
        for eps, error in ((0.1, 1.2e-6), (0.02, 5.4e-4), (0.01, 1.0)):
            result = pinn.train_pinn(eps)
            self.assertAlmostEqual(pinn.max_error(result) / error, 1, delta=0.1)
        self.assertLess(result.loss_history[-1], 1e-10)
        fine = np.linspace(0, 1, pinn.N_EVAL)
        peak = np.abs(pinn.pde_residual(result.theta, fine, 0.01)).max()
        self.assertAlmostEqual(peak, 400, delta=30)

    def test_remedies(self):
        remedies = list(pinn.compare_remedies().values())
        _, crowded, added, lowered = remedies
        self.assertTrue(np.all(crowded > 0.9))
        self.assertEqual(np.sum(added < 0.01), 1)
        self.assertLess(lowered.max(), 7.5e-3)
        self.assertGreater(lowered.min(), 2e-4)
        fine = [
            pinn.max_error(pinn.train_pinn(0.01, n_collocation=200, seed=s))
            for s in range(5)
        ]
        self.assertEqual(np.sum(np.array(fine) < 4e-4), 4)
        self.assertAlmostEqual(max(fine), 0.6, delta=0.05)

    def test_differences(self):
        errors = []
        for n in (101, 201, 401, 801):
            u = pinn.finite_differences(0.01, n)
            exact = pinn.exact_solution(np.linspace(0, 1, n), 0.01)
            errors.append(np.abs(u - exact).max())
        ratios = np.array(errors[:-1]) / errors[1:]
        np.testing.assert_allclose(ratios[1:], 4, atol=0.4)

    def test_blasius(self):
        theta, evaluations = pinn.train_blasius()
        shear = pinn.network(theta, np.array([0.0]))[2][0]
        self.assertAlmostEqual(shear, 0.332061, places=5)
        self.assertEqual(evaluations, 1000)
        self.assertAlmostEqual(pinn.blasius_reference([0.0])[2, 0], 0.332057, places=6)

    def test_blasius_against_shooting(self):
        shear, solution = load("algorithms/blasius_falkner_skan").solve()
        eta = np.linspace(0, 8, 41)
        reference = pinn.blasius_reference(eta)
        self.assertAlmostEqual(reference[2, 0], shear, places=7)
        np.testing.assert_allclose(reference, solution.sol(eta), atol=1e-6)

    def test_inverse(self):
        study = pinn.inverse_study()
        for name, mean, spread in (
            ("differences", 0.022, 0.004),
            ("network", 0.0501, 0.0007),
            ("solver", 0.0500, 0.0006),
        ):
            digits = 3 if name == "differences" else 4
            self.assertAlmostEqual(study[name].mean(), mean, places=digits)
            self.assertAlmostEqual(study[name].std(ddof=1), spread, places=digits)
        self.assertAlmostEqual(np.sqrt(6) * 0.01 / 0.02**2, 61, delta=0.5)

    def test_exercises(self):
        self.assertAlmostEqual(1 + 0.01 * np.log(0.01), 0.954, places=3)
        self.assertEqual(np.sum(np.linspace(0, 1, 50) > 0.954), 3)
        self.assertAlmostEqual(10 / 0.046, 218, delta=1)
        t = np.tanh(0.5)
        self.assertAlmostEqual(3 * (1 - t * t), 2.359, places=3)
        self.assertAlmostEqual(-12 * t * (1 - t * t), -4.361, places=3)


class PinnJacobianTests(unittest.TestCase):
    """The hand-written Jacobians agree with central differences."""

    def check(self, residual, jacobian, p, *args):
        numeric = np.empty_like(jacobian(p, *args))
        for k in range(p.size):
            shift = np.zeros(p.size)
            shift[k] = 1e-6
            up, down = residual(p + shift, *args), residual(p - shift, *args)
            numeric[:, k] = (up - down) / 2e-6
        exact = jacobian(p, *args)
        np.testing.assert_allclose(exact, numeric, atol=1e-6 * np.abs(exact).max())

    def test_jacobians(self):
        theta = pinn.initial_parameters(np.random.default_rng(3))
        x = np.linspace(0, 1, 7)
        self.check(pinn.residual_vector, pinn.residual_jacobian, theta, x, 0.1)
        eta = np.linspace(0, 8, 9)
        self.check(pinn.blasius_residual, pinn.blasius_jacobian, theta / 4, eta)
        p = np.append(theta, np.log(0.1))
        args = (x, np.sin(x), np.linspace(0, 1, 11))
        self.check(pinn.inverse_residual, pinn.inverse_jacobian, p, *args)


if __name__ == "__main__":
    unittest.main()
