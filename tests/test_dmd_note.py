"""Every number quoted in the note on dynamic mode decomposition."""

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


script = load("algorithms/dynamic_mode_decomposition")


class HandExampleTests(unittest.TestCase):
    def test_four_snapshots(self):
        x = np.array([[8.0, 0], [0, 4], [-2, 0], [0, -1]]).T
        x1, x2 = x[:, :-1], x[:, 1:]
        np.testing.assert_allclose(x2 @ x1.T, [[0, -8], [34, 0]])
        np.testing.assert_allclose(x1 @ x1.T, [[68, 0], [0, 16]])
        a = x2 @ np.linalg.pinv(x1)
        np.testing.assert_allclose(a, [[0, -0.5], [0.5, 0]], atol=1e-15)
        np.testing.assert_allclose(a @ x[:, 3], [0.5, 0], atol=1e-15)
        lam = script.dmd(x, 2)[0]
        np.testing.assert_allclose(np.sort(lam.imag), [-0.5, 0.5])
        self.assertAlmostEqual(np.log(0.5) / 0.1, -6.9, places=1)


class WakeTests(unittest.TestCase):
    def test_cycle_and_growth(self):
        wake = load("algorithms/cylinder_wake_modes")
        data = wake.simulate()
        lam, f, _ = wake.cycle_dmd(data)
        np.testing.assert_allclose(np.abs(lam), 1, atol=1e-4)
        np.testing.assert_allclose(np.sort(f)[3:], [0, 0.163, 0.327, 0.490], atol=6e-4)
        pod = wake.weighted_pod(data.velocity[:, -wake.N_CYCLE :], data.double_weights)
        m = wake.mean_field(data, pod)
        self.assertAlmostEqual(m.sigma, 0.121, places=3)
        self.assertAlmostEqual(m.omega / (2 * np.pi), 0.115, places=3)
        self.assertAlmostEqual(0.163 / 0.115, 1.4, delta=0.03)
        i, j = (np.searchsorted(data.times, t) for t in (40, 100))
        size = np.hypot(m.a[0], m.a[1])
        forecast = size[i] * np.exp(m.sigma * (data.times[j] - data.times[i]))
        self.assertAlmostEqual(forecast, 32, delta=0.5)
        self.assertAlmostEqual(forecast / size[j], 17, delta=0.7)


class SyntheticTests(unittest.TestCase):
    def setUp(self):
        s = script
        self.x = np.linspace(s.X_MIN, s.X_MAX, s.N_X)
        self.t = s.DT * np.arange(s.N_TOTAL)
        self.clean, self.noisy = s.make_field(self.x, self.t)
        self.fit = s.dmd(self.noisy[:, : s.N_TRAIN], s.RANK)

    def test_eigenvalues_and_errors(self):
        s, (lam, modes, amps) = script, self.fit
        truth = s.true_continuous_eigenvalues()
        order = s.match_eigenvalues(lam, np.exp(truth * s.DT))
        found = np.log(lam[order]) / s.DT
        quoted = {
            0: (-0.0014, 1.9992),
            -0.15: (-0.2046, 5.0048),
            0.05: (0.0403, 7.9993),
        }
        for true, value in zip(truth, found, strict=True):
            g, w = quoted[round(true.real, 2)]
            self.assertAlmostEqual(value.real, g, places=4)
            self.assertAlmostEqual(abs(value.imag), w, places=4)
        prediction = np.real(s.dmd_predict(lam, modes, amps, s.N_TOTAL))
        error = s.relative_error(prediction, self.clean)
        self.assertAlmostEqual(100 * error[: s.N_TRAIN].mean(), 5.6, places=1)
        self.assertAlmostEqual(100 * error[-1], 12.2, places=1)
        size = np.linalg.norm(self.clean[:, -1])
        shapes = s.true_spatial_modes(self.x)
        for k, share, miss in ((1, 2, 1.5), (2, 69, 11.9)):
            true = np.real(shapes[:, k] * np.exp(truth[k] * self.t[-1]))
            j = order[k]
            guess = 2 * np.real(modes[:, j] * amps[j] * lam[j] ** (s.N_TOTAL - 1))
            self.assertAlmostEqual(100 * np.linalg.norm(true) / size, share, delta=0.5)
            self.assertAlmostEqual(
                100 * np.linalg.norm(true - guess) / size, miss, delta=0.05
            )
        self.assertAlmostEqual(np.exp(-0.0097 * 10), 0.91, places=2)

    def test_noise_bias(self):
        exact, fb, tls = script.growth_rate_bias((0.05, 0.1, 0.15))
        np.testing.assert_allclose(exact[:2], [0, -0.15], atol=5e-3)
        np.testing.assert_allclose(fb, 0.05, atol=6e-3)
        np.testing.assert_allclose(tls, 0.05, atol=6e-3)

    def test_aliasing(self):
        self.assertAlmostEqual(np.pi / 8, 0.39, places=2)
        self.assertAlmostEqual(2 * np.pi / 8, 0.79, places=2)

    def test_mean_subtraction(self):
        q = self.noisy[:, :12]
        lam = script.dmd(q - q.mean(axis=1, keepdims=True), 11)[0]
        np.testing.assert_allclose(np.abs(lam), 1, atol=1e-8)
        turns = np.angle(lam) * 12 / (2 * np.pi)
        np.testing.assert_allclose(turns, np.round(turns), atol=1e-7)
        q = self.noisy[:, : script.N_TRAIN]
        q = q - q.mean(axis=1, keepdims=True)
        full = script.dmd(q, 199)[0]
        np.testing.assert_allclose(np.abs(full), 1, atol=1e-8)
        cut = np.log(script.dmd(q, 6)[0]) / script.DT
        cut = cut[np.argsort(cut.imag)][3:]
        np.testing.assert_allclose(cut.imag, [2, 5, 8], atol=0.01)
        np.testing.assert_allclose(cut.real, [-0.0014, -0.2046, 0.0403], atol=2e-3)


class ExerciseTests(unittest.TestCase):
    def test_eigenvalue(self):
        self.assertAlmostEqual(np.log(0.98) / 0.01, -2.02, places=2)
        self.assertAlmostEqual(0.3 / (2 * np.pi * 0.01), 4.77, places=2)
        self.assertAlmostEqual(np.log(2) / 2.02, 0.343, places=3)

    def test_roots_of_unity(self):
        roots = np.roots([1, 1, 1])
        np.testing.assert_allclose(np.abs(np.angle(roots)), 2 * np.pi / 3)

    def test_noisy_rotation(self):
        k = np.arange(20000)
        x = np.array([np.cos(0.3 * k), np.sin(0.3 * k)])
        x += 0.1 * np.random.default_rng(0).standard_normal(x.shape)
        self.assertAlmostEqual(1 / 1.02, 0.9804, places=4)
        self.assertAlmostEqual(np.log(1 / 1.02) / 0.01, -1.98, places=2)
        lam = np.abs(script.dmd(x, 2)[0])
        np.testing.assert_allclose(lam, 0.9804, atol=2e-3)
        clean = np.abs(script.dmd_total_least_squares(x, 2))
        np.testing.assert_allclose(clean, 1, atol=1e-3)

    def test_blocks(self):
        self.assertEqual((10**4 - 256) // 128 + 1, 77)
        self.assertEqual((10**4 - 512) // 256 + 1, 38)
        self.assertAlmostEqual(2000 / 256, 7.81, places=2)
        self.assertAlmostEqual(2000 / 512, 3.91, places=2)


if __name__ == "__main__":
    unittest.main()
