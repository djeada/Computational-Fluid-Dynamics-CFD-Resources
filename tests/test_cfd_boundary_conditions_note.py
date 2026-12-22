"""The open-boundary solver and every number quoted in the boundary-conditions note."""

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


bc = load("algorithms/open_boundary_conditions")
ghost = load("algorithms/ghost_cell_boundary_conditions")


class SolverTests(unittest.TestCase):
    def test_reflections(self):
        after = 0.8 / bc.SOUND_SPEED
        x, (fixed,), _ = bc.march_duct("fixed pressure", (after,))
        mirror = -bc.AMPLITUDE * np.exp(-((x - 0.6) ** 2) / (2 * bc.PULSE_WIDTH**2))
        np.testing.assert_allclose(fixed, mirror, atol=0.05)
        _, (open_end,), _ = bc.march_duct("non-reflecting", (after,))
        self.assertLess(np.max(np.abs(open_end)), 1e-3)

    def test_relaxed_outlet_matches_the_formula(self):
        # The whole pulse is a sum of frequencies, so compare one Fourier component.
        after = 0.99 / bc.SOUND_SPEED
        x, (p,), _ = bc.march_duct("relaxed", (after,), n=800, rate=20000.0)
        k = 2 * np.pi * 3.0
        omega = k * bc.SOUND_SPEED
        reflected = np.trapezoid(p * np.exp(-1j * k * x), x)
        incident = bc.AMPLITUDE * bc.PULSE_WIDTH * np.sqrt(2 * np.pi)
        incident *= np.exp(-0.5 * (k * bc.PULSE_WIDTH) ** 2)
        ratio = abs(reflected) / incident
        self.assertAlmostEqual(ratio, abs(bc.reflection_coefficient(omega, 2e4)), 2)

    def test_advection_diffusion_against_exact(self):
        errors = []
        for n in (200, 400):
            x, phi = bc.advect_diffuse(n, "fixed value")
            errors.append(np.max(np.abs(phi - bc.exact_fixed_value(x))))
        self.assertAlmostEqual(np.log2(errors[0] / errors[1]), 2, delta=0.1)
        np.testing.assert_allclose(bc.exact_fixed_value([0.0, 1.0]), [1, 0], atol=1e-12)
        for n in (10, 100):
            _, phi = bc.advect_diffuse(n, "zero gradient")
            np.testing.assert_allclose(phi, 1, rtol=1e-12)


def plate(n, ghost_node):
    """Solve -phi'' = 2, phi(0) = 0, phi'(1) = 0 on n intervals."""
    a = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = np.full(n, 2.0 / n**2)
    if ghost_node:
        a[-1, -2] = -2
    else:
        a[-1, -2:], b[-1] = (-1, 1), 0
    return np.linalg.solve(a, b)


class NoteNumberTests(unittest.TestCase):
    def test_plate(self):
        np.testing.assert_allclose(plate(2, False), [0.5, 0.5])
        np.testing.assert_allclose(plate(2, True), [0.75, 1.0])
        self.assertAlmostEqual((0.75 - 0.5) / 0.75, 0.33, places=2)
        np.testing.assert_allclose(plate(4, False), [0.375, 0.625, 0.75, 0.75])

    def test_fin_errors(self):
        ratios = [
            ghost.max_error("fd", n, 1) / ghost.max_error("fd", n, 2) for n in (4, 512)
        ]
        self.assertAlmostEqual(ratios[0], 18, delta=0.5)
        self.assertAlmostEqual(ratios[1], 2000, delta=200)

    def test_wall_cell(self):
        q = 40 / (0.01 + 0.005)
        self.assertAlmostEqual(q, 2667, delta=0.5)
        self.assertAlmostEqual(20 + q / 100, 46.7, places=1)
        self.assertAlmostEqual(4000 / q, 1.5)

    def test_outlets(self):
        self.assertAlmostEqual(bc.advect_diffuse(10, "fixed value")[1][-1], 2.5, 2)
        self.assertAlmostEqual(1e3 * 0.8 / bc.SOUND_SPEED, 2.35, places=2)
        self.assertAlmostEqual(bc.RELAXATION / (4 * np.pi), 159, delta=0.5)
        for frequency, size in ((10, 0.998), (1000, 0.157)):
            r = abs(bc.reflection_coefficient(2 * np.pi * frequency, 2000.0))
            self.assertAlmostEqual(r, size, places=3)
        k = 0.25 * bc.SOUND_SPEED / 1.0
        self.assertAlmostEqual(k, 85)
        self.assertAlmostEqual(k / (4 * np.pi), 7, delta=0.3)

    def test_step_outlet(self):
        # Channel of length 24 with a step of length 4 and height 0.5.
        self.assertAlmostEqual((24 - 4) / 0.5, 40)
        self.assertGreater(40 / 6.06, 6)

    def test_exercises(self):
        k = 0.25 * 800 / 0.5
        self.assertAlmostEqual(k, 400)
        r = abs(bc.reflection_coefficient(2 * np.pi * 500, k))
        self.assertAlmostEqual(r, 0.064, places=3)
        self.assertAlmostEqual(2 * 80 - 70, 90)


if __name__ == "__main__":
    unittest.main()
