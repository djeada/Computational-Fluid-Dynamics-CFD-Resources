"""Numbers quoted in the note on flow feature extraction."""

import contextlib
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


def load(path):
    name = "feature_extraction_" + Path(path).name
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / path / "main.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


flow = load("plots/flow_regime_clustering")
sensors = load("algorithms/gappy_pod_reconstruction")


def two_means(points, centres):
    """Rounds of k-means on a line: (labels, centres, objective)."""
    points, centres = np.array(points, float), np.array(centres, float)
    while True:
        labels = np.argmin(np.abs(points[:, None] - centres), axis=1)
        centres = np.array([points[labels == j].mean() for j in (0, 1)])
        yield labels, centres, np.sum((points - centres[labels]) ** 2)


def printed(path):
    """What a script prints, run in a temporary folder."""
    with tempfile.TemporaryDirectory() as folder:
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            load(path).main(["--no-show", "--output", folder])
    return out.getvalue()


class ScriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.X, cls.true, cls.t = flow.make_snapshots()[:3]
        cls.study = flow.vortex_study()

    def test_size_and_switches(self):
        self.assertEqual(self.X.shape, (4608, 660))
        self.assertEqual(np.sum(self.true >= 0), 612)
        self.assertEqual(len(flow.SCHEDULE), 7)

    def test_moving_vortex_needs_many_modes(self):
        errors = self.study["errors"]
        np.testing.assert_allclose(errors[[2, 6]], [0.61, 0.21], atol=0.006)
        self.assertEqual(np.argmax(errors < 0.01), 14)

    def test_diffusion_coordinate_orders_the_snapshots(self):
        c = self.study["coordinate"]
        step = np.diff(c * np.sign(c[-1] - c[0]))
        self.assertTrue(np.all(step > 0))
        shape = -np.cos(np.pi * self.study["centres"] / flow.VORTEX_LENGTH)
        self.assertGreater(abs(np.corrcoef(c, shape)[0, 1]), 0.999)

    def test_overlap_of_two_vortices(self):
        x = self.study["centres"]
        F = self.study["snapshots"]
        for d, expected in ((1.0, 0.61), (3.0, 0.011)):
            i, j = np.searchsorted(x, [3.0, 3.0 + d - 1e-9])
            c = F[:, i] @ F[:, j] / np.linalg.norm(F[:, i]) / np.linalg.norm(F[:, j])
            self.assertAlmostEqual(c, np.exp(-(d**2) / 2), places=3)
            self.assertAlmostEqual(c, expected, delta=0.004)

    def test_silhouette(self):
        points = np.array([[0.0], [1.0], [5.0], [6.0]])
        a, b = 1.0, np.array([5.5, 4.5, 4.5, 5.5])
        expected = np.mean((b - a) / b)
        value = flow.silhouette(points, np.array([0, 0, 1, 1]))
        self.assertAlmostEqual(value, expected)

    def test_silhouette_does_not_find_three(self):
        pod = flow.compute_pod(self.X)
        coeffs = pod.coefficients[: flow.N_POD].T
        _, scores, _ = flow.cluster_count_study(coeffs)
        np.testing.assert_allclose(scores[[1, 2, 7]], [0.52, 0.51, 0.56], atol=0.006)

    def test_cluster_visited_only_at_the_end(self):
        P = flow.transition_matrix(np.array([0, 0, 1]), 2)
        np.testing.assert_allclose(P, [[0.5, 0.5], [0, 0]])


class HandCalculationTests(unittest.TestCase):
    def test_k_means_by_hand(self):
        rounds = two_means([0, 1, 5, 6], [0, 1])
        self.assertAlmostEqual(next(rounds)[2], 14)
        _, centres, J = next(rounds)
        np.testing.assert_allclose([*centres, J], [0.5, 5.5, 1])

    def test_exercise_k_means(self):
        rounds = two_means([0, 2, 3, 9, 10], [2, 3])
        self.assertAlmostEqual(next(rounds)[2], 30.67, places=2)
        _, centres, J = next(rounds)
        np.testing.assert_allclose([*centres, J], [1.67, 9.5, 5.17], atol=0.005)

    def test_transitions(self):
        labels = np.array([1, 1, 2, 2, 2, 1, 3, 3, 1, 1]) - 1
        P = flow.transition_matrix(labels, 3)
        np.testing.assert_allclose(P[0], [0.5, 0.25, 0.25])
        self.assertAlmostEqual(0.96**5, 0.815, places=3)
        self.assertAlmostEqual(1 / (1 - 0.96**5), 5.4, places=1)

    def test_pivoted_sensors(self):
        rows = np.array([[0.9, 0], [0.8, 0.3], [0.1, 0.6]])
        det = lambda i, j, r: abs(np.linalg.det(r[[i, j]]))  # noqa: E731
        self.assertAlmostEqual(det(0, 2, rows), 0.54)
        self.assertAlmostEqual(det(0, 1, rows), 0.27)
        rows = np.array([[0.7, 0.1], [0.6, -0.5], [0.2, 0.6]])
        values = [det(0, 1, rows), det(1, 2, rows), det(0, 2, rows)]
        np.testing.assert_allclose(values, [0.41, 0.46, 0.40])

    def test_threshold_of_a_square_matrix(self):
        beta = 1.0
        root = beta + 1 + np.sqrt(beta**2 + 14 * beta + 1)
        lam = np.sqrt(2 * (beta + 1) + 8 * beta / root)
        self.assertAlmostEqual(lam, 4 / np.sqrt(3))


class OtherScriptTests(unittest.TestCase):
    def test_sensors(self):
        text = printed("algorithms/gappy_pod_reconstruction")
        for part in (
            "p =  10: QR 0.325, random median 4.380",
            "p =  20: QR 0.292, random median 0.566",
            "p =  80: QR 0.282, random median 0.281",
        ):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
