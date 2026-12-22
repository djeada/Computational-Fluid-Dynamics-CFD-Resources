"""Fanno and Rayleigh relations and every number quoted in the note."""

import importlib.util
import unittest
from math import log, pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(name):
    path = ROOT / "scripts/plots" / name / "main.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


duct = load("fanno_rayleigh_flow")
pipe = load("compressible_vs_incompressible")
fanno, rayleigh, invert = duct.fanno, duct.rayleigh, duct.invert
R, CP = duct.R, duct.CP


def choked_flow(mach):
    """Mass flow for a fixed reservoir, up to a constant."""
    return mach * (1 + 0.2 * mach**2) ** -3


def behind_shock(mach):
    return sqrt((1 + 0.2 * mach**2) / (1.4 * mach**2 - 0.2))


class RelationTests(unittest.TestCase):
    def test_fanno_differential_equation(self):
        for mach in (0.3, 0.7, 1.5, 3.0):
            h = 1e-5
            slope = (fanno(mach + h)["length"] - fanno(mach - h)["length"]) / (2 * h)
            speed = [m * sqrt(fanno(m)["T"]) for m in (mach - h, mach + h)]
            growth = log(speed[1] / speed[0]) / (2 * h)
            expected = 1.4 * mach**2 / (2 * (1 - mach**2)) * -slope
            self.assertAlmostEqual(growth, expected, places=6)

    def test_rayleigh_differential_equations(self):
        for mach in (0.3, 0.9, 2.0):
            h = 1e-5
            low, high = rayleigh(mach - h), rayleigh(mach + h)
            now = rayleigh(mach)
            heat = (high["T0"] - low["T0"]) * 1.2 / now["T"]  # dq / (c_p T)
            temperature = log(high["T"] / low["T"])
            expected = (1 - 1.4 * mach**2) / (1 - mach**2) * heat
            self.assertAlmostEqual(temperature, expected, delta=1e-9)
            loss = log(high["p0"] / low["p0"])
            total = log(high["T0"] / low["T0"])
            self.assertAlmostEqual(loss, -0.7 * mach**2 * total, delta=1e-9)

    def test_shock_ends_lie_on_both_lines(self):
        behind = behind_shock(2.0)
        self.assertAlmostEqual(behind, 0.577, places=3)
        for relation in (fanno, rayleigh):
            after, before = relation(behind), relation(2.0)
            self.assertAlmostEqual(after["p"] / before["p"], 4.5, places=9)
            self.assertAlmostEqual(after["T"] / before["T"], 1.6875, places=9)
        for relation, quoted in (
            (fanno, (1.8371, 0.4082)),
            (rayleigh, (1.6364, 0.3636)),
        ):
            values = [relation(m)["p"] for m in (behind, 2.0)]
            np.testing.assert_allclose(values, quoted, atol=5.1e-5)

    def test_choked_requests_are_refused(self):
        with self.assertRaises(ValueError):
            duct.pipe_profile(0.3, 20.0)
        with self.assertRaises(ValueError):
            duct.heated_mach(0.2, 2.5e6, 403.2)
        with self.assertRaises(ValueError):
            pipe.compressible_flow(np.array([14.0]))


class NoteNumberTests(unittest.TestCase):
    def test_tables(self):
        table = """0.2 14.533 1.1905 5.4554 2.9635
        0.3 5.2993 1.1788 3.6191 2.0351
        0.5 1.0691 1.1429 2.1381 1.3398
        0.8 0.0723 1.0638 1.2893 1.0382
        1.5 0.1360 0.8276 0.6065 1.1762
        2 0.3050 0.6667 0.4082 1.6875
        3 0.5222 0.4286 0.2182 4.2346"""
        for row in table.splitlines():
            mach, *quoted = map(float, row.split())
            values = [fanno(mach)[key] for key in ("length", "T", "p", "p0")]
            np.testing.assert_allclose(
                values, quoted, atol=3e-4 if mach == 0.2 else 6e-5
            )
        table = """0.2 0.1736 0.2066 2.2727 1.2346
        0.3 0.3469 0.4089 2.1314 1.1985
        0.5 0.6914 0.7901 1.7778 1.1141
        0.845154 0.9796 1.0286 1.2000 1.0116
        2 0.7934 0.5289 0.3636 1.5031
        3 0.6540 0.2803 0.1765 3.4245"""
        for row in table.splitlines():
            mach, *quoted = map(float, row.split())
            values = [rayleigh(mach)[key] for key in ("T0", "T", "p", "p0")]
            np.testing.assert_allclose(values, quoted, atol=6e-5)

    def test_choking_lengths(self):
        self.assertAlmostEqual(fanno(1e6)["length"], 0.8215, places=4)
        self.assertAlmostEqual(0.8215 / 0.02, 41, delta=0.1)
        share = 1 - fanno(0.3)["length"] / fanno(0.2)["length"]
        self.assertAlmostEqual(share, 0.635, places=3)
        self.assertAlmostEqual(fanno(0.8)["length"] / 0.02, 3.6, delta=0.05)

    def test_pipe_example(self):
        self.assertAlmostEqual(fanno(0.3)["length"] / duct.FRICTION, 13.25, places=2)
        _, mach, pressure = duct.pipe_profile(0.3, 8.0)
        last = mach[-1]
        self.assertAlmostEqual(last, 0.412, places=3)
        self.assertAlmostEqual(pressure[-1] / 1e3, 144.5, delta=0.05)
        total = 300 * 1.018
        cold = total / (1 + 0.2 * last**2)
        self.assertAlmostEqual(total, 305.4, delta=0.05)
        self.assertAlmostEqual(cold, 295.4, delta=0.05)
        first_speed = 0.3 * sqrt(1.4 * R * 300)
        self.assertAlmostEqual(first_speed, 104.2, delta=0.05)
        self.assertAlmostEqual(last * sqrt(1.4 * R * cold), 142.0, delta=0.05)
        head = 200 * 1.018**3.5
        self.assertAlmostEqual(head, 212.9, delta=0.05)
        loss = fanno(last)["p0"] / fanno(0.3)["p0"]
        self.assertAlmostEqual(head * loss, 162.4, delta=0.05)
        flow = 200e3 / (R * 300) * first_speed * pi * 0.05**2 / 4
        self.assertAlmostEqual(flow, 0.475, places=3)
        dynamic = 0.7 * 200 * 0.09
        self.assertAlmostEqual(dynamic, 12.6, places=6)
        self.assertAlmostEqual(3.2 * dynamic, 40, delta=0.5)
        self.assertAlmostEqual(200 - pressure[-1] / 1e3, 55.5, delta=0.05)

    def test_comparison_with_constant_density(self):
        x = np.array([0.0, 2.0, 13.0])
        speed, pressure, density = pipe.compressible_flow(x)
        flat_speed, flat_pressure, _ = pipe.incompressible_flow(x)
        np.testing.assert_allclose(speed * density, speed[0] * density[0])
        self.assertTrue(0.05 < speed[1] / flat_speed[1] - 1 < 0.07)
        self.assertAlmostEqual(speed[2] / speed[0], 2.5, delta=0.05)
        ratio = (pressure[0] - pressure[2]) / (flat_pressure[0] - flat_pressure[2])
        self.assertAlmostEqual(ratio, 1.92, places=2)
        # Momentum over the whole pipe: pressure force = momentum gain + friction.
        x = np.linspace(0, 13, 20001)
        speed, pressure, density = pipe.compressible_flow(x)
        shear = 0.02 / 0.05 * 0.5 * density * speed**2
        friction = np.sum(0.5 * (shear[1:] + shear[:-1]) * np.diff(x))
        gain = density[0] * speed[0] * (speed[-1] - speed[0])
        self.assertAlmostEqual((gain + friction) / (pressure[0] - pressure[-1]), 1, 5)
        # The assumed profile has the stated mean over the round cross-section.
        r = 1 - np.linspace(0, 1, 200001)[::-1] ** 4  # fine near the wall
        area_mean = np.trapezoid(2 * r * pipe.profile(r), r)
        self.assertAlmostEqual(area_mean, 1.0, places=5)

    def test_long_pipe(self):
        slow = invert(fanno, "length", 8.0)
        self.assertAlmostEqual(slow, 0.256, places=3)
        self.assertAlmostEqual(choked_flow(slow) / choked_flow(0.3), 0.866, delta=6e-4)
        limit = float(fanno(0.3)["length"]) / duct.FRICTION
        for inlet, length, kilopascal in ((0.3, limit, 55), (slow, 20.0, 48)):
            end = duct.pipe_profile(inlet, length)[2][-1]
            self.assertAlmostEqual(end / 1e3, kilopascal, delta=0.5)
        after = behind_shock(3.0)
        self.assertAlmostEqual(after, 0.475, places=3)
        self.assertAlmostEqual(fanno(after)["length"], 1.292, places=3)

    def test_combustor(self):
        sonic = 403.2 / rayleigh(0.2)["T0"]
        total = 403.2 + 8e5 / CP
        self.assertAlmostEqual(total, 1199.6, delta=0.05)
        self.assertAlmostEqual(sonic, 2323, delta=0.5)
        self.assertAlmostEqual(total / sonic, 0.5164, places=4)
        last = duct.heated_mach(0.2, 8e5, 403.2)
        self.assertAlmostEqual(last, 0.393, places=3)
        ratio = {k: rayleigh(last)[k] / rayleigh(0.2)[k] for k in ("T", "p", "p0")}
        self.assertAlmostEqual(400 * ratio["T"], 1164, delta=0.5)
        self.assertAlmostEqual(150 * ratio["p"], 130.3, delta=0.05)
        head = 150 * 1.008**3.5
        self.assertAlmostEqual(head, 154.2, delta=0.05)
        self.assertAlmostEqual(head * ratio["p0"], 144.9, delta=0.05)
        self.assertAlmostEqual(0.2 * sqrt(1.4 * R * 400), 80.2, delta=0.05)
        warm = sqrt(1.4 * R * 400 * ratio["T"])
        self.assertAlmostEqual(last * warm, 268.6, delta=0.05)
        self.assertAlmostEqual(150 * (1 + 1.4 * 0.04), 158.4, delta=0.05)
        limit = duct.maximum_heat(0.2, 403.2)
        self.assertAlmostEqual(limit / 1e3, 1929, delta=0.5)
        hottest = 400 * rayleigh(1 / sqrt(1.4))["T"] / rayleigh(0.2)["T"]
        self.assertAlmostEqual(hottest, 1991, delta=0.5)
        self.assertAlmostEqual(hottest - 400 / rayleigh(0.2)["T"], 55, delta=0.5)
        self.assertAlmostEqual(1 - 1 / rayleigh(0.2)["p0"], 0.19, places=2)
        choked = 403.2 + 2.5e6 / CP
        self.assertAlmostEqual(choked, 2892, delta=0.5)
        self.assertAlmostEqual(403.2 / choked, 0.1394, places=4)
        slow = invert(rayleigh, "T0", 403.2 / choked)
        self.assertAlmostEqual(slow, 0.177, places=3)
        self.assertAlmostEqual(choked_flow(slow) / choked_flow(0.2), 0.89, places=2)

    def test_exercises(self):
        last = invert(fanno, "length", float(fanno(3.0)["length"]) - 0.4, True)
        self.assertAlmostEqual(last, 1.462, places=3)
        for key, quoted, delta in (
            ("T", 1.96, 5e-3),
            ("p", 2.87, 5e-3),
            ("p0", 0.272, 5e-4),
        ):
            self.assertAlmostEqual(
                fanno(last)[key] / fanno(3.0)[key], quoted, delta=delta
            )
        self.assertAlmostEqual(400 / rayleigh(0.3)["T0"], 1153, delta=0.5)
        self.assertAlmostEqual(duct.maximum_heat(0.3, 400) / 1e3, 757, delta=0.5)
        last = duct.heated_mach(3.0, 3e5, 840.0, supersonic=True)
        self.assertAlmostEqual(last, 1.591, places=3)
        self.assertAlmostEqual(840 + 3e5 / CP, 1138.7, delta=0.05)
        self.assertAlmostEqual(840 / rayleigh(3.0)["T0"], 1284.4, delta=0.05)
        self.assertAlmostEqual(300 * rayleigh(last)["T"] / rayleigh(3.0)["T"], 756, 0)
        self.assertAlmostEqual(rayleigh(last)["p0"] / rayleigh(3.0)["p0"], 0.342, 3)
        self.assertAlmostEqual(duct.maximum_heat(3.0, 840) / 1e3, 446, delta=0.5)
        start = fanno(0.05)
        for length, exact, simple, mach in (
            (30, 0.946, 0.948, 0.053),
            (150, 0.687, 0.738, 0.073),
        ):
            last = invert(fanno, "length", float(start["length"]) - length)
            self.assertAlmostEqual(last, mach, places=3)
            self.assertAlmostEqual(fanno(last)["p"] / start["p"], exact, places=3)
            self.assertAlmostEqual(1 - 0.7 * 0.05**2 * length, simple, delta=6e-4)
        self.assertAlmostEqual(1 - fanno(last)["rho"] / start["rho"], 0.31, places=2)
        estimate = 0.7 * 0.09 * log(1199.6 / 403.2)
        self.assertAlmostEqual(estimate, 0.0687, places=4)
        self.assertAlmostEqual(np.exp(-estimate), 0.934, places=3)
        exact = duct.heated_mach(0.2, 8e5, 403.2)
        ratio = rayleigh(exact)["p0"] / rayleigh(0.2)["p0"]
        self.assertAlmostEqual(ratio, 0.939, places=3)


if __name__ == "__main__":
    unittest.main()
