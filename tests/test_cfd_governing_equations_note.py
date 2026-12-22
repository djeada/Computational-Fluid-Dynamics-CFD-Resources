"""The equation-form script and every number quoted in the governing-equations note for CFD."""

import importlib.util
import unittest
from pathlib import Path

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


forms = load("plots/pde_types_and_conservation_form")


class SolverTests(unittest.TestCase):
    def test_conservative_form_keeps_the_account(self):
        x, u = forms.march_burgers("conservative")
        supply = 0.5 * (forms.U_LEFT**2 - forms.U_RIGHT**2) * forms.T_END
        start = np.where(x < forms.X_SHOCK, forms.U_LEFT, forms.U_RIGHT)
        self.assertAlmostEqual(np.mean(u) - np.mean(start), supply, places=6)

    def test_pulses_solve_their_equations(self):
        x, t, h, k = 0.3, 0.4, 1e-3, 1e-3
        for pulse in (forms.wave_pulse, forms.diffusion_pulse):
            pxx = (pulse(x + h, t) - 2 * pulse(x, t) + pulse(x - h, t)) / h**2
            if pulse is forms.wave_pulse:
                left = (pulse(x, t + k) - 2 * pulse(x, t) + pulse(x, t - k)) / k**2
                right = forms.WAVE_SPEED**2 * pxx
            else:
                left = (pulse(x, t + k) - pulse(x, t - k)) / (2 * k)
                right = forms.DIFFUSIVITY * pxx
            self.assertAlmostEqual(left / right, 1, delta=1e-3)

    def test_laplace_is_converged(self):
        _, _, phi = forms.laplace_pulse(41)
        inner = phi[2:, 1:-1] + phi[:-2, 1:-1] + phi[1:-1, 2:] + phi[1:-1, :-2]
        self.assertLess(np.max(np.abs(inner - 4 * phi[1:-1, 1:-1])), 1e-9)
        self.assertGreater(phi[1:-1, 1:-1].min(), 0)


class NoteNumberTests(unittest.TestCase):
    def test_shock(self):
        self.assertAlmostEqual(forms.exact_shock_speed(), 0.7)
        exact = forms.X_SHOCK + 0.7 * 0.8
        for n in (100, 800):
            right = forms.shock_position(forms.march_burgers("conservative", n)[1])
            self.assertAlmostEqual(right, exact, places=6)
        wrong = forms.shock_position(forms.march_burgers("primitive", 800)[1])
        self.assertAlmostEqual((wrong - 0.2) / 0.8, 0.49, delta=5e-3)
        wrong = forms.shock_position(forms.march_burgers("primitive")[1])
        self.assertAlmostEqual(exact - wrong, 0.17, places=2)
        still = forms.march_burgers("primitive", left=1.0, right=0.0)[1]
        self.assertAlmostEqual(forms.shock_position(still, 1.0, 0.0), 0.2)

    def test_one_step_by_hand(self):
        self.assertAlmostEqual(0.2 - 0.5 * (0.5 * 0.2**2 - 0.5 * 1.2**2), 0.55)
        self.assertAlmostEqual(0.2 - 0.5 * 0.2 * (0.2 - 1.2), 0.30)

    def test_real_shock(self):
        g, p1, t1, mach = 1.4, 101325.0, 288.15, 2.0
        rho1 = p1 / (287.05 * t1)
        u1 = mach * np.sqrt(g * 287.05 * t1)
        ratio = (g + 1) * mach**2 / ((g - 1) * mach**2 + 2)
        rho2, u2 = rho1 * ratio, u1 / ratio
        p2 = p1 * (1 + 2 * g / (g + 1) * (mach**2 - 1))
        for value, quoted, places in (
            (rho1, 1.225, 3), (rho2, 3.267, 3), (u1, 680.6, 1), (u2, 255.2, 1),
            (p1 / 1e3, 101.3, 1), (p2 / 1e3, 456.0, 1), (rho1 * u1, 833.7, 0),
            ((rho1 * u1**2 + p1) / 1e3, 668.8, 0), ((rho2 * u2**2 + p2) / 1e3, 668.8, 0),
        ):  # fmt: skip
            self.assertAlmostEqual(value, quoted, places=places)

    def test_pressure_in_one_cell(self):
        gain = 1e-3 / (1000 * 0.01)
        self.assertAlmostEqual(gain, 1e-4)
        outward = np.array([1.0, -0.8, 0.1, 0.1])
        p = -outward.sum() / (4 * gain)
        self.assertAlmostEqual(p, -1000)
        np.testing.assert_allclose(outward + gain * p, [0.9, -0.9, 0, 0], atol=1e-12)
        outward = np.array([1.0, -0.8, 0.1])
        p = -outward.sum() / (3 * gain)
        self.assertAlmostEqual(p, -1000)
        self.assertAlmostEqual((30 + 340) / 30, 12, delta=0.5)
        self.assertAlmostEqual(0.3**2 / 2, 0.045)

    def test_disturbances(self):
        self.assertAlmostEqual(forms.diffusion_pulse(0.5, 0.1), 3e-9, delta=5e-10)
        self.assertAlmostEqual(forms.diffusion_pulse(0.5, 1.0), 1.3e-2, delta=5e-4)
        self.assertLess(forms.wave_pulse(0.5, 0.1), 1e-14)

    def test_exercises(self):
        s = 2 / 3 * (1.2**3 - 0.2**3) / (1.2**2 - 0.2**2)
        self.assertAlmostEqual(s, 0.819, places=3)
        self.assertAlmostEqual(np.sqrt(12) / 6, 0.577, places=3)
        self.assertAlmostEqual(np.degrees(np.arctan(np.sqrt(12) / 6)), 30)
        alpha = 1e-6 / 7
        self.assertAlmostEqual(alpha * 1e7, 1.43, places=2)
        self.assertAlmostEqual(1e-3 / alpha, 7000)
        self.assertAlmostEqual(2 * alpha * 1e6, 0.29, places=2)


if __name__ == "__main__":
    unittest.main()
