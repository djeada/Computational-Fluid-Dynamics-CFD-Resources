"""Numbers quoted in the note on centres of mass and centroids."""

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


cen = load("plots/statics_composite_centroid")


class NoteTests(unittest.TestCase):
    def near(self, value, quoted, tol):
        gap = np.abs(np.asarray(value, dtype=float) - quoted)
        self.assertTrue(np.all(gap <= tol), f"{value} is not {quoted} (+- {tol})")

    def test_bus(self):
        mass, height = cen.bus_centre(upper=40)
        self.near([mass, height], [12.8, 1.59], [1e-9, 5e-3])
        self.near([cen.tipping_angle(1.2), cen.tipping_angle(height)], [41, 33], 0.5)
        drop = cen.tipping_angle(1.2) - cen.tipping_angle(height)
        self.near(drop, 8, 0.5)
        self.near(2 * 300 / 6.371e6, 1e-4, 1e-5)

    def test_strips(self):
        x = np.array([0.5, 1.5, 2.5, 3.5])
        y = 3 * (x / 4) ** 2
        self.near(y, [0.047, 0.422, 1.172, 2.297], 5e-4)
        self.near(y * x, [0.023, 0.633, 2.930, 8.039], 6e-4)
        self.near(y**2 / 2, [0.001, 0.089, 0.687, 2.638], 6e-4)
        self.near([(y * x).sum(), (y**2 / 2).sum()], [11.625, 3.415], 6e-4)
        self.near(cen.spandrel_strips(4), [3.938, 2.95, 0.87], [6e-4, 5e-3, 5e-3])
        self.near(cen.spandrel_strips(4000), [4, 3, 0.9], 1e-6)
        _, a, b = cen.spandrel_strips(4)
        self.assertLess(1 - a / 3, 0.02)
        self.assertLess(1 - b / 0.9, 0.04)
        _, c, d = cen.spandrel_strips(8)
        self.near([(3 - a) / (3 - c), (0.9 - b) / (0.9 - d)], 4, 0.15)

    def test_parts(self):
        parts = cen.t_section_parts()
        self.near(cen.composite_centroid(parts)[2], 70, 1e-9)
        total = cen.second_moment(parts, 70)
        self.near(total / 1e6, 3.33, 5e-3)
        flange, web = 80000 + 2400 * 400, 20 * 80**3 / 12 + 1600 * 900
        self.near([flange / 1e6, web / 1e6], [1.040, 2.293], 5e-4)
        shifted = 2400 * 400 + 1600 * 900
        self.near(shifted / total, 0.72, 5e-3)
        self.assertGreater(total / (total - shifted), 3)
        area, x, y = cen.composite_centroid(cen.plate_parts())
        self.near([area, x, y], [26598, 127.4, 62.7], [0.5, 0.05, 0.05])
        self.near(cen.plate_centroid_exact(), [area, x, y], [0.1, 1e-3, 1e-3])

    def test_pappus_and_ruler(self):
        self.near(
            [2 * np.pi * 50 * np.pi * 9, 2 * np.pi * 50 * 6 * np.pi], [8883, 5922], 0.5
        )
        self.near([30 / 12, 30**3 / 12], [2.5, 2250], 1e-9)

    def test_exercises(self):
        self.near(4 / (3 * np.pi), 0.424, 5e-4)
        slope = [cen.tipping_angle(cen.bus_centre(upper=n)[1]) for n in (28, 29)]
        self.assertGreater(slope[0], 35)
        self.assertLess(slope[1], 35)
        self.near(1.05 / np.tan(np.radians(35)), 1.4996, 5e-5)
        tube = (60 * 100**3 - 50 * 90**3) / 12
        self.near([tube / 1e6, 1500**2 / 12], [1.96, 1.875e5], [5e-3, 1])
        self.near(tube / (1500**2 / 12), 10, 0.5)
        self.near([9.81 * 2.5 * 6, 2.5 + 4.5 / 15], [147, 2.8], 0.2)


if __name__ == "__main__":
    unittest.main()
