"""Every number quoted in notes/applied_mechanics/mechanical_systems/bearings.md."""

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


brg = load("algorithms/bearings_journal_reynolds")


class BearingsNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_rolling_bearing(self):
        load = 0.56 * 5 + 1.45 * 2
        life = brg.rating_life(load)
        self.quoted(
            (load, 5.70, 1e-9),
            (life, 133, 0.5),
            (life * 1e6 / (60 * 1800), 1230, 5),
            (1230 / 24 / 7, 7, 0.4),
            (1e6 / 1500 / 60, 11, 0.2),
        )
        self.quoted(
            (brg.rating_life(load / 2) / life, 8, 1e-9),
            (60 * 1800 * 20000 / 1e6, 2160, 1e-9),
            (5.70 * 2160 ** (1 / 3), 73.7, 0.05),
            (73.7 / 29.1, 2.5, 0.05),
            (20000 / 1232, 16, 0.5),
        )
        self.quoted(
            (brg.survival(1.0), 0.9, 1e-9), (brg.reliability_factor(0.5), 3.5, 0.05)
        )

    def test_journal_example(self):
        mean, ratio = 1e4 / 0.0064, 40 / 0.06
        s = 0.025 * 20 / mean * ratio**2
        self.quoted((mean / 1e6, 1.56, 0.005), (ratio, 667, 0.5), (s, 0.142, 5e-4))
        self.quoted(
            (0.4 + 0.2 * np.log(0.264 / s) / np.log(0.264 / 0.121), 0.56, 0.005)
        )
        state = brg.example_bearing()
        self.quoted(
            (state["eps"], 0.56, 0.001),
            (1e6 * state["h_min"], 26, 0.5),
            (state["attitude"], 53, 0.5),
            (state["pressure"].max() / 1e6, 3.6, 0.05),
        )
        self.assertGreater(state["pressure"].max(), 2 * mean)
        petroff = 2 * np.pi**2 * 0.025 * 20 / mean * ratio
        power = state["friction"] * 1e4 * 40 * np.pi * 0.04
        self.quoted(
            (petroff, 0.0042, 5e-5), (state["friction"], 0.0054, 5e-5), (power, 270, 5)
        )
        self.quoted((2 * 1e6 * state["h_min"], 53, 0.5), (80 / 0.053, 1500, 20))

    def test_agreement_with_raimondi_boyd(self):
        for eps, table in ((0.4, 0.264), (0.6, 0.121), (0.8, 0.0446), (0.9, 0.0188)):
            theta, zeta, p = brg.solve_finite(eps)
            s, _ = brg.sommerfeld_and_attitude(theta, p, 2.0, zeta[1] - zeta[0])
            self.assertLess(abs(s / table - 1), 0.015)

    def test_finite_bearing_carries_half(self):
        long = brg.solve_long(0.6)[1].max()
        finite = brg.solve_finite(0.6)[2].max()
        self.quoted((finite / long, 0.5, 0.1))

    def test_film_exponents(self):
        self.quoted((1 - 10**-0.073, 0.15, 0.006))

    def test_exercises(self):
        self.quoted(
            (60 * 1450 * 20000 / 1e6, 1740, 0),
            (3.5 * 1740 ** (1 / 3), 42.1, 0.05),
            (1740 / 0.25, 6960, 0),
            (3.5 * 6960 ** (1 / 3), 66.8, 0.05),
            (0.9**5, 0.59, 0.005),
        )
        s = 0.1422 / 4
        eps = 0.8 + 0.1 * np.log(0.0446 / s) / np.log(0.0446 / 0.0188)
        self.quoted(
            (s, 0.0356, 6e-5),
            (eps, 0.826, 5e-4),
            (brg.eccentricity(s), 0.832, 2e-3),
            (60 * (1 - eps), 10, 0.5),
        )
        lam = 0.35 / np.hypot(0.10, 0.15)
        self.quoted(
            (lam, 1.94, 0.005),
            (3 / lam, 1.55, 0.006),
            ((3 / lam) ** (1 / 0.68), 1.9, 0.05),
        )


if __name__ == "__main__":
    unittest.main()
