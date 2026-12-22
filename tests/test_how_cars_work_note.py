"""Check the numbers in the note on how cars work."""

import importlib.util
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def load(path):
    path = ROOT / "scripts" / path / "main.py"
    spec = importlib.util.spec_from_file_location(path.parent.name + "_cw", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


car = load("algorithms/car_road_load_and_quarter_car")

G = 9.81
KMH = 1 / 3.6


class RoadLoadTest(unittest.TestCase):
    def test_forces(self):
        self.assertAlmostEqual(car.road_load(0.0), 147, delta=0.2)
        self.assertAlmostEqual(car.aero_force(50 * KMH), 78, delta=0.5)
        self.assertAlmostEqual(car.aero_force(120 * KMH), 449, delta=0.5)
        equal = np.sqrt(2 * 1500 * G * 0.010 / (1.225 * 0.30 * 2.2))
        self.assertAlmostEqual(equal, 19.1, delta=0.05)
        self.assertAlmostEqual(equal / KMH, 69, delta=0.5)

    def test_energy(self):
        for speed, energy in ((50, 6.3), (90, 11.1), (120, 16.6)):
            computed = car.constant_speed_energy(speed * KMH)
            self.assertAlmostEqual(computed, energy, delta=0.05)
        top = car.road_load(120 * KMH)
        self.assertAlmostEqual(top, 596, delta=0.5)
        self.assertAlmostEqual(top * 120 * KMH / 1e3, 19.9, delta=0.05)
        low = car.road_load(50 * KMH) * 50 * KMH / 1e3
        self.assertAlmostEqual(low, 3.1, delta=0.05)
        slope = np.arctan(0.05)
        self.assertAlmostEqual(1500 * G * np.sin(slope), 735, delta=0.5)
        self.assertGreater(np.cos(np.arctan(0.14)), 0.99)

    def test_roll_out(self):
        self.assertAlmostEqual(596 / 1550 * 3.6, 1.4, delta=0.03)
        t, speed = car.coastdown()
        self.assertAlmostEqual(speed[0] / KMH, 120, delta=0.5)
        self.assertAlmostEqual(speed[-1] / KMH, 20, delta=1)
        self.assertAlmostEqual(t[-1] / 60, 2.5, delta=0.1)


class EngineTest(unittest.TestCase):
    def test_engine(self):
        self.assertAlmostEqual(1 - 10**-0.4, 0.60, delta=0.003)
        self.assertAlmostEqual(1.2e6 * 2e-3 / (4 * np.pi), 191, delta=0.2)
        self.assertAlmostEqual(100 * KMH / 0.31 * 60 / (2 * np.pi), 860, delta=5)
        rpm = np.linspace(1000, 6500, 5501)
        torque = car.engine_torque(rpm)
        self.assertAlmostEqual(torque.max(), 190, delta=0.5)
        power = torque * rpm * 2 * np.pi / 60
        self.assertAlmostEqual(power.max() / 1e3, 104, delta=0.5)

    def test_gears(self):
        first = car.gear_force(np.linspace(1, 70, 3000), 0)[0].max()
        self.assertAlmostEqual(first / 1e3, 8.1, delta=0.05)
        self.assertAlmostEqual(car.traction_limit() / 1e3, 6.2, delta=0.05)
        self.assertAlmostEqual(car.gear_force(100 * KMH, 4)[0] / 1e3, 1.8, delta=0.05)
        self.assertAlmostEqual(car.top_speed() / KMH, 214, delta=0.5)
        self.assertAlmostEqual(car.sprint_time(), 9.4, delta=0.05)
        self.assertAlmostEqual(car.sprint_time(car.motor_force), 8.5, delta=0.05)


class BrakeTest(unittest.TestCase):
    def test_slip(self):
        slip = np.linspace(0, 1, 2001)
        for tyre in (car.TYRE_DRY, car.TYRE_WET):
            grip = car.tyre_friction(slip, tyre)
            self.assertLess(grip[-1], 0.95 * grip.max())
            peak = slip[grip.argmax()]
            self.assertTrue(0.08 < peak < 0.20)

    def test_wet_stop(self):
        t, speed, rim = car.brake_one_wheel(car.BRAKE_TORQUE)
        self.assertAlmostEqual(np.trapezoid(speed, t), 62, delta=0.5)
        self.assertAlmostEqual(t[np.argmax(rim <= 0)], 0.4, delta=0.05)
        t, speed, _ = car.brake_one_wheel(car.BRAKE_TORQUE, abs_on=True)
        self.assertAlmostEqual(np.trapezoid(speed, t), 55, delta=0.5)

    def test_by_hand(self):
        speed = 100 * KMH
        self.assertAlmostEqual(speed, 27.8, delta=0.03)
        braking = speed**2 / (2 * 0.9 * G)
        self.assertAlmostEqual(braking, 43.7, delta=0.05)
        self.assertAlmostEqual(speed + braking, 71.5, delta=0.05)
        energy = 0.5 * 1500 * speed**2
        self.assertAlmostEqual(energy / 1e3, 579, delta=0.5)
        self.assertAlmostEqual(energy / (4186 * 85), 1.5, delta=0.15)

    def test_balance(self):
        self.assertAlmostEqual(1.5 / 2.7, 0.56, delta=0.005)
        self.assertAlmostEqual(car.ideal_front_share(0.9), 0.74, delta=0.002)
        self.assertAlmostEqual(car.ideal_front_share(0.3), 0.62, delta=0.004)
        front, rear = car.lock_decelerations(0.6)
        self.assertAlmostEqual(rear / G, 0.69, delta=0.005)
        self.assertLess(rear, front)


class RideTest(unittest.TestCase):
    def test_frequencies(self):
        series = 22e3 * 200e3 / 222e3
        self.assertAlmostEqual(series, 19820, delta=1)
        self.assertAlmostEqual(np.sqrt(series / 400) / 2 / np.pi, 1.12, delta=0.005)
        self.assertAlmostEqual(np.sqrt(222e3 / 40) / 2 / np.pi, 11.9, delta=0.05)

    def test_dampers(self):
        soft, hard = (
            car.quarter_car_response(np.array([3.0]), z)[0][0] for z in (0.2, 0.5)
        )
        self.assertAlmostEqual(hard / soft, 2, delta=0.1)

    def test_compromise(self):
        ratios = np.linspace(0.05, 1, 96)
        rms = np.array([car.ride_rms(z) for z in ratios])
        self.assertAlmostEqual(ratios[rms[:, 0].argmin()], 0.17, delta=0.011)
        self.assertAlmostEqual(rms[:, 0].min(), 0.60, delta=0.005)
        best = rms[:, 1].argmin()
        self.assertAlmostEqual(ratios[best], 0.42, delta=0.011)
        self.assertAlmostEqual(rms[best, 0] / rms[:, 0].min(), 1.19, delta=0.01)
        stiff = np.array([car.ride_rms(z, spring=44e3)[0] for z in ratios])
        self.assertTrue(np.all(stiff > rms[:, 0]))

    def test_drag_area(self):
        self.assertGreater(0.32 * 2.8, 0.36 * 2.2)


class ExerciseTest(unittest.TestCase):
    def test_all(self):
        force = 200 * 3.5 * 4.1 * 0.90 / 0.31
        self.assertAlmostEqual(force, 8330, delta=5)
        self.assertAlmostEqual(force / 1400, 5.95, delta=0.005)
        self.assertAlmostEqual(0.9 * 0.6 * 1400 * G, 7420, delta=5)

        pressure = 1200 / (np.pi * 0.01**2)
        self.assertAlmostEqual(pressure / 1e6, 3.82, delta=0.005)
        piston = pressure * np.pi * 0.025**2
        self.assertAlmostEqual(piston, 7500, delta=1)
        self.assertAlmostEqual(piston / 300, 25)

        for use, distance in ((6.3, 840), (11.1, 475), (16.6, 319)):
            self.assertAlmostEqual(5280 / use, distance, delta=2)
        share = 449.2 / 596.3
        self.assertAlmostEqual(share, 0.75, delta=0.005)
        self.assertAlmostEqual(319 / (1 - 0.1 * share) - 319, 26, delta=0.3)

        self.assertAlmostEqual(car.road_load(25.0), 400, delta=0.5)
        sine = (40e3 / 25 - 400) / (1500 * G)
        self.assertAlmostEqual(sine, 0.0816, delta=1e-4)
        self.assertAlmostEqual(np.tan(np.arcsin(sine)), 0.082, delta=2e-4)


if __name__ == "__main__":
    unittest.main()
