"""Every number quoted in notes/applied_mechanics/control_systems/pid_controllers.md."""

import importlib.util
import unittest
from pathlib import Path

import matplotlib
import numpy as np
from scipy import signal

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]


def load(folder):
    path = ROOT / "scripts" / folder / "main.py"
    spec = importlib.util.spec_from_file_location(folder.replace("/", "_"), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pid = load("algorithms/control_pid_tuning")


class ControlPidNoteTests(unittest.TestCase):
    def quoted(self, *triples):
        """Each triple: computed value, value in the note, tolerance."""
        for value, note, tol in triples:
            with self.subTest(note=note):
                self.assertAlmostEqual(float(value), note, delta=tol)

    def test_single_terms(self):
        self.quoted(
            (1 / (1 + 2 * 0.5), 0.5, 1e-9),
            (1 / (1 + 2 * 1.5), 0.25, 1e-9),
            (1 / (1 + 2 * 2.8), 0.15, 0.005),
        )
        off = {"ti": 1e15, "td": 0.0}
        self.quoted((pid.simulate({"kc": 0.5} | off)[1][-1], 0.5, 1e-3))
        for gains, over in (
            ({"kc": 1.5, "ti": 10.0, "td": 0.0}, 40),
            ({"kc": 1.5, "ti": 10.0, "td": 1.2}, 14),
        ):
            y = pid.simulate(gains)[1]
            self.quoted((100 * (y.max() - 1), over, 0.5), (y[-1], 1.0, 1e-3))

    def test_tuning_and_relay(self):
        ku, tu = pid.ultimate_gain_period()
        self.quoted((ku, 2.95, 0.006), (tu, 10.8, 0.05))
        _, _, ku_relay, tu_relay = pid.relay_test()
        self.quoted(
            (tu_relay, 10.6, 0.05),
            (ku_relay, 2.45, 0.005),
            (100 * (1 - tu_relay / tu), 2, 0.5),
            (100 * (1 - ku_relay / ku), 17, 0.5),
        )

    def test_comparison_table(self):
        rows = (
            (pid.zn_step_pid(), 2.00, 6.0, 1.5, 1.34, 53, 28.7, 0.27),
            (pid.zn_ultimate_pid(), 1.77, 5.4, 1.35, 1.62, 50, 22.6, 0.28),
            (pid.simc_pi(), 0.83, 10, 0, 3.14, 4, 18.2, 0.39),
        )
        for gains, kc, ti, td, gm, over, settle, dip in rows:
            t, y, *_ = pid.simulate(gains)
            overshoot, settling = pid.step_metrics(t, y, 1.0)
            load = pid.simulate(gains, setpoint=0.0, load=-0.5)[1]
            self.quoted(
                (gains["kc"], kc, 0.005),
                (gains["ti"], ti, 0.05),
                (gains["td"], td, 0.005),
                (pid.loop_margins(gains)["gm"], gm, 0.005),
                (100 * (y.max() - 1), over, 0.5),
                (settling, settle, 0.05),
                (-load.min(), dip, 0.005),
                (-np.trapezoid(load, t), 0.5 * ti / kc, 0.05),
            )

    def test_margins_without_crossover(self):
        """A weak P controller never reaches |L| = 1; this raised an IndexError."""
        margins = pid.loop_margins({"kc": 0.4, "ti": 1e15, "td": 0.0})
        self.assertEqual(margins["pm"], np.inf)
        self.quoted((margins["gm"], 2.945 / 0.4, 0.02))

    def test_windup(self):
        limits = (pid.U_MIN, pid.U_MAX)
        t, y, asked, _ = pid.simulate(pid.simc_pi(), u_limits=limits, anti_windup=False)
        over, settle = pid.step_metrics(t, y, 1.0)
        self.quoted(
            (100 * (y.max() - 1), 15.4, 0.05),
            (settle, 48, 0.5),
            (asked.max(), 1.08, 0.005),
        )
        t, y, *_ = pid.simulate(pid.simc_pi(), u_limits=limits)
        self.quoted(
            (max(y.max() - 1, 0), 0, 1e-3), (pid.step_metrics(t, y, 1.0)[1], 31, 0.5)
        )

    def test_code_in_the_note(self):
        text = (
            ROOT / "notes/applied_mechanics/control_systems/pid_controllers.md"
        ).read_text()
        scope = {}
        exec(text.split("```python\n")[1].split("```")[0], scope)  # noqa: S102
        gains = pid.zn_step_pid()
        a, state, y = np.exp(-0.001), {"i": 0.0, "d": 0.0, "y_prev": 0.0}, [0.0]
        held = [0.0] * 300
        for _ in range(3000):
            held.append(
                scope["pid_step"](
                    state,
                    1.0,
                    y[-1],
                    gains["kc"],
                    gains["ti"],
                    gains["td"],
                    10.0,
                    3.0,
                    0.01,
                    -9e9,
                    9e9,
                )
            )
            y.append(a * y[-1] + 2 * (1 - a) * held[-301])
        np.testing.assert_allclose(y, pid.simulate(gains, t_end=30.0)[1], atol=1e-9)

    def test_cruise_control(self):
        self.quoted((1200 * 0.25, 300, 1e-9), (2 * 0.8 * 0.5 * 1200 - 19.8, 940, 0.5))

    def test_exercises(self):
        self.quoted((2 / 6, 0.333, 5e-4), (2 * 1.5, 3.0, 1e-9))
        slow = pid.simc_pi(theta=5.0)
        self.quoted(
            (slow["kc"], 0.5, 1e-9), (slow["ti"], 10, 1e-9), (0.5 * 10 / 0.5, 10, 1e-9)
        )
        self.quoted(
            (np.sort(np.roots([1, 4, 3, 12]).real)[-1], 0, 1e-9),
            (2 * np.pi / np.sqrt(3), 3.63, 0.005),
        )
        self.quoted(
            (0.6 * 12, 7.2, 1e-9), (3.6276 / 2, 1.81, 0.005), (3.6276 / 8, 0.45, 0.005)
        )
        self.quoted(
            (4 / 3 + 0.075, 1.408, 5e-4),
            (10 / 6 * 1.4083, 2.35, 0.005),
            (3 * 33.8 / 15.4, 6.58, 0.005),
            (12 / 11.6, 1.03, 0.005),
            (2.347 / 2, 1.17, 0.005),
        )

    def test_exercise_poles(self):
        num, den = [10, 4, 0.25], [1, 3, 12, 4, 0.25]
        poles = np.sort_complex(np.roots(den))
        zeros = np.sort(np.roots(num))
        self.quoted(
            (poles[0].real, -1.32, 0.005),
            (abs(poles[0].imag), 3.05, 0.005),
            (poles[2].real, -0.27, 0.005),
            (poles[3].real, -0.08, 0.005),
        )
        self.quoted((zeros[0], -0.32, 0.005), (zeros[1], -0.08, 0.005))
        t = np.linspace(0, 100, 100001)
        y = signal.step((num, den), T=t)[1]
        self.quoted(
            (100 * (y.max() - 1), 16, 0.5), (pid.step_metrics(t, y, 1.0)[1], 2.8, 0.05)
        )


if __name__ == "__main__":
    unittest.main()
