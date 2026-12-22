"""Numbers quoted in the note on wave loading, and two fixed bugs."""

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


mo = load("algorithms/fluid_loading_morison_wave_force")
ws = load("plots/fluid_loading_wave_spectra")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_dispersion(self):
        omega = 2 * np.pi / 10
        k0 = omega**2 / 9.81
        k = k0 / np.sqrt(np.tanh(k0 * 20))
        self.near(
            [omega, k0, np.tanh(k0 * 20), k],
            [0.6283, 0.0402, 0.667, 0.0493],
            6e-5 + 5e-4 * np.array([0, 0, 1, 0]),
        )
        steps = []
        for _ in range(2):
            th = np.tanh(k * 20)
            slope = 9.81 * th + 9.81 * k * 20 * (1 - th**2)
            k -= (9.81 * k * th - omega**2) / slope
            steps.append(k)
        self.near(steps, [0.05184, 0.05183], 5e-6)
        k = mo.wave_number(omega, 20.0)
        length = 2 * np.pi / k
        self.near([length, length / 10], [121, 12.1], [0.5, 0.05])
        self.near(9.81 * 100 / (2 * np.pi), 156, 0.2)
        off = np.array([156.1, 10 * np.sqrt(9.81 * 20)]) / length - 1
        self.near(off, [0.29, 0.155], 0.005)

    def test_motion(self):
        omega, k = 2 * np.pi / 10, mo.wave_number(2 * np.pi / 10, 20.0)
        shape = mo.depth_decay(np.array([0.0, -20.0]), k, 20.0)
        self.near(shape, [1.29, 0.81], 0.005)
        self.near(3 * omega * shape, [2.43, 1.53], 0.005)
        self.near(3 * omega**2 * shape[0], 1.53, 0.006)

    def test_pile(self):
        self.near(1025 * 2 * np.pi * 1.525 / 1e3, 9.8, 0.05)
        self.near(0.5 * 1025 * 2 * 2.427**2 / 1e3, 6.0, 0.05)
        f_d, f_i = mo.force_amplitudes()
        self.near([f_d / 1e3, f_i / 1e3], [69, 147], 0.5)
        phase = np.linspace(-np.pi, np.pi, 1441)
        _, _, total, moment = mo.pile_force(phase)
        self.near([total.max() / 1e3, moment.max() / 1e6], [147, 1.59], [0.5, 0.005])
        self.near(np.degrees(phase[total.argmax()]), -90, 1)
        _, _, total, moment = mo.pile_force(phase, stretch=True)
        self.near([total.max() / 1e3, moment.max() / 1e6], [156, 1.87], [0.5, 0.005])

    def test_brace(self):
        f_d, f_i = mo.force_amplitudes(diameter=0.5)
        self.near([f_d / 1e3, f_i / 1e3], [17.3, 9.2], 0.05)
        self.near(mo.peak_force(f_d, f_i) / 1e3, 18.5, 0.05)
        phase = np.linspace(-np.pi, np.pi, 7201)
        _, _, total, m0 = mo.pile_force(phase, diameter=0.5)
        self.near(np.degrees(phase[total.argmax()]), -15.4, 0.5)
        m1 = mo.pile_force(phase, diameter=0.5, stretch=True)[3]
        self.near(m1.max() / m0.max() - 1, 0.31, 0.01)

    def test_keulegan_carpenter(self):
        self.near(np.array([0.5, 1]) * np.pi**2 * 2, [9.9, 19.7], 0.05)
        self.near([24.27 / 2, 24.27 / 0.5], [12.1, 48.5], 0.05)
        self.near(mo.drag_to_inertia_ratio(19.74), 1, 1e-3)

    def test_diffraction(self):
        ka = np.array([0.1, 0.25, 0.5, 0.75, 1, 1.5, 2])
        quoted = [2.02, 2.06, 2.01, 1.73, 1.37, 0.84, 0.56]
        self.near(mo.maccamy_fuchs_cm(ka), quoted, 0.0051)
        ka = mo.wave_number(2 * np.pi / 10, 40.0) * 20
        cm = mo.maccamy_fuchs_cm(ka)
        self.near([ka, cm, 2 / cm - 1], [0.86, 1.57, 0.27], 0.006)

    def test_deep_water_does_not_overflow(self):
        f_d, f_i = mo.force_amplitudes(depth=1500.0, height=2.0, period=4.0)
        self.assertTrue(np.isfinite(f_d) and np.isfinite(f_i))
        phase = np.linspace(-np.pi, np.pi, 721)
        total = mo.pile_force(phase, depth=1500.0, height=2.0, period=4.0)[2]
        self.near(total.max() / mo.peak_force(f_d, f_i), 1, 1e-3)

    def test_spectra(self):
        omega = np.linspace(0.2, 3, 200001)
        peaks = [ws.jonswap(omega, g)[0].max() for g in (1.0, 3.3)]
        self.near(peaks, [2.05, 4.44], 0.005)

    def test_record_does_not_repeat(self):
        # Equally spaced frequencies made the record return, inverted, after 895 s.
        t, eta = ws.random_sea(3.3, duration=1200.0)
        lag = int(round(895.35 / (t[1] - t[0])))
        r = np.corrcoef(eta[:-lag], eta[lag:])[0, 1]
        self.assertLess(abs(r), 0.5)

    def test_storms(self):
        storms = ws.storm_heights()
        heights = np.concatenate(storms)
        self.near(np.mean([s.size for s in storms]), 1500, 10)
        self.near(
            [np.mean(heights > 4), ws.rayleigh_exceedance(4)], [0.11, 0.135], 0.002
        )
        largest = np.array([s.max() for s in storms])
        self.near([largest.min(), largest.max()], [6.4, 8.2], 0.05)
        self.near(ws.largest_wave(1495) - largest.mean(), 0.5, 0.05)
        self.near(ws.largest_wave(1000, 1.0), 1.86, 0.005)

    def test_force_spectrum(self):
        omega = np.linspace(0.1, 6, 20000)
        transfer = 1025 * 2 * np.pi * omega**2 / mo.wave_number(omega, 20.0)
        s = transfer**2 * ws.jonswap(omega, 3.3)[0]
        m0, m2 = np.trapezoid(s, omega), np.trapezoid(omega**2 * s, omega)
        rate = np.sqrt(m2 / m0) / (2 * np.pi)
        self.near([np.sqrt(m0) / 1e3, rate], [55.2, 0.150], [0.05, 5e-4])
        self.near(rate * 10800, 1620, 5)
        factor = np.sqrt(2 * np.log(1620))
        self.near([factor, 55.2 * factor], [3.84, 212], [0.005, 0.5])

    def test_exercises(self):
        # 1
        deep = 9.81 * 64 / (2 * np.pi)
        k = mo.wave_number(2 * np.pi / 8, 15.0)
        length = 2 * np.pi / k
        shallow = 8 * np.sqrt(9.81 * 15)
        self.near([deep, deep / 8, length, shallow], [99.9, 12.5, 81.8, 97.0], 0.06)
        self.near(
            [k, deep / length - 1, shallow / length - 1],
            [0.0768, 0.22, 0.19],
            [5e-5, 0.005, 0.005],
        )
        # 2, 3
        u, a = np.pi * 4 / 8, 2 * np.pi**2 * 4 / 64
        self.near([u, u * 8, u * 8 / 0.3], [1.57, 12.6, 41.9], 0.05)
        self.near(41.9 / 19.7, 2.1, 0.05)
        f_i, f_d = 1025 * 2 * np.pi / 4 * a, 0.5 * 1025 * u**2
        peak = float(mo.peak_force(f_d, f_i))
        self.near([a, f_i, f_d, peak], [1.234, 1986, 1265, 2045], [5e-4, 1, 1, 1])
        angle = np.degrees(np.arcsin(f_i / (2 * f_d)))
        self.near(
            [f_i / (2 * f_d), angle, angle / 45], [0.785, 52, 1.15], [5e-4, 0.5, 0.005]
        )
        self.near(
            [(f_i + f_d), (f_i + f_d) / peak, peak / f_i],
            [3251, 1.59, 1.03],
            [1, 0.005, 0.005],
        )
        # 4
        self.near([ws.largest_wave(n, 6.0) for n in (1000, 2000)], [11.2, 11.7], 0.05)
        self.near(ws.rayleigh_exceedance(9.0, 6.0), 0.011, 2e-4)
        # 5
        self.near([1.2 * 1.05 / 0.7, 1.2**2], [1.8, 1.44], 1e-9)


if __name__ == "__main__":
    unittest.main()
