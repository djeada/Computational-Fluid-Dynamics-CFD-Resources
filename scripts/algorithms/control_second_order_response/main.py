"""Step responses of the standard second-order system and their time-domain specifications.

Simulates G(s) = wn^2 / (s^2 + 2 zeta wn s + wn^2) for several damping ratios,
measures rise time (10-90 %), peak time, percentage overshoot and 2 % settling
time from the computed responses, compares them with the closed-form formulas
M_p = exp(-pi zeta / sqrt(1 - zeta^2)), t_p = pi / w_d and t_s = 4 / (zeta wn),
and draws the responses beside the pole locations. A last figure compares a
gravity-drained tank, whose outflow grows with the square root of the level,
with the first-order model obtained by linearizing it.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
from scipy.integrate import solve_ivp

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

OMEGA_N = 2.0  # natural frequency (rad/s)
ZETAS = (0.1, 0.3, 0.5, 0.7, 1.0, 2.0)  # damping ratios of the printed table
PLOTTED = ((0.1, C.red), (0.3, C.orange), (0.7, C.blue), (2.0, C.violet))
ANNOTATED_ZETA = 0.3  # response whose specifications are annotated
SETTLING_BAND = 0.02  # settling tolerance (fraction of the final value)
T_END = 20.0  # simulated time (s)
N_TIME = 20001  # time samples (dt = 1 ms)

# Gravity-drained tank, A dh/dt = q - k_v sqrt(h).
TANK_AREA = 1.0  # A (m^2)
TANK_LEVEL = 1.0  # operating level (m)
TANK_FLOW = 0.01  # inflow that holds the operating level (m^3/s)


def second_order_system(zeta, omega_n=OMEGA_N):
    """Return the LTI object of wn^2 / (s^2 + 2 zeta wn s + wn^2)."""
    return signal.lti([omega_n**2], [1.0, 2.0 * zeta * omega_n, omega_n**2])


def step_response(zeta, omega_n=OMEGA_N, t_end=T_END, n=N_TIME):
    """Simulate the unit step response; returns (t, y)."""
    t = np.linspace(0.0, t_end, n)
    t, y = signal.step(second_order_system(zeta, omega_n), T=t)
    return t, y


def _crossing_time(t, y, level):
    """First time at which y reaches level, by linear interpolation (NaN if never)."""
    reached = y >= level
    if not reached.any():
        return np.nan
    i = int(np.argmax(reached))
    if i == 0:
        return t[0]
    return t[i - 1] + (level - y[i - 1]) * (t[i] - t[i - 1]) / (y[i] - y[i - 1])


def step_metrics(t, y, y_final=1.0, band=SETTLING_BAND):
    """Rise time (10-90 %), peak time, overshoot (fraction) and settling time.

    A quantity that the simulated window is too short to show is NaN.
    """
    rise = _crossing_time(t, y, 0.9 * y_final) - _crossing_time(t, y, 0.1 * y_final)
    k_peak = int(np.argmax(y))
    overshoot = max(0.0, (y[k_peak] - y_final) / y_final)
    peak_time = t[k_peak] if overshoot > 0 else np.nan
    outside = np.nonzero(np.abs(y - y_final) > band * abs(y_final))[0]
    if not outside.size:
        settling = t[0]
    elif outside[-1] + 1 < len(t):
        settling = t[outside[-1] + 1]
    else:
        settling = np.nan  # still outside the band at the end
    return {
        "rise_time": rise,
        "peak_time": peak_time,
        "overshoot": overshoot,
        "settling_time": settling,
    }


def overshoot_formula(zeta):
    """Percentage overshoot as a fraction, exp(-pi zeta / sqrt(1 - zeta^2))."""
    zeta = np.asarray(zeta, dtype=float)
    out = np.zeros_like(zeta)
    under = zeta < 1.0
    out[under] = np.exp(-np.pi * zeta[under] / np.sqrt(1.0 - zeta[under] ** 2))
    return out


def peak_time_formula(zeta, omega_n=OMEGA_N):
    """t_p = pi / (wn sqrt(1 - zeta^2)) for an underdamped system."""
    return np.pi / (omega_n * np.sqrt(1.0 - zeta**2))


def settling_time_estimate(zeta, omega_n=OMEGA_N):
    """Estimate t_s = 4 / |Re p| from the slowest pole (4 / (zeta wn) if zeta < 1)."""
    zeta = np.asarray(zeta, dtype=float)
    over = np.sqrt(np.maximum(zeta**2 - 1.0, 0.0))
    return 4.0 / (omega_n * (zeta - over))


def poles(zeta, omega_n=OMEGA_N):
    """Roots of s^2 + 2 zeta wn s + wn^2."""
    return np.roots([1.0, 2.0 * zeta * omega_n, omega_n**2])


def zeta_from_overshoot(mp):
    """Damping ratio that gives overshoot fraction mp (inverse of the formula)."""
    a = -np.log(mp)
    return a / np.sqrt(np.pi**2 + a**2)


def tank_resistance(level=TANK_LEVEL, flow=TANK_FLOW):
    """R = 2 h / q (s/m^2), the inverse slope of the outflow curve at the operating point."""
    return 2.0 * level / flow


def tank_step(flow_change, t):
    """Level (m) after a step in the inflow: (exact, linearized) at the times t (s)."""
    valve = TANK_FLOW / np.sqrt(TANK_LEVEL)

    def rate(_, h):
        return (TANK_FLOW + flow_change - valve * np.sqrt(np.maximum(h, 0.0))) / (
            TANK_AREA
        )

    exact = solve_ivp(
        rate, (t[0], t[-1]), [TANK_LEVEL], t_eval=t, rtol=1e-9, atol=1e-11
    ).y[0]
    r = tank_resistance()
    linear = TANK_LEVEL + r * flow_change * (1 - np.exp(-t / (TANK_AREA * r)))
    return exact, linear


def make_figure(results):
    """Step responses for four damping ratios beside the poles that cause them."""
    fig, (ax, plane) = plt.subplots(1, 2, figsize=(12, 5), width_ratios=[1.45, 1])
    for zeta, color in PLOTTED:
        t, y = results[zeta]["t"], results[zeta]["y"]
        ax.plot(t, y, color=color, label=rf"$\zeta$ = {zeta}")
        p = poles(zeta)
        plane.plot(p.real, p.imag, "x", color=color, ms=11, mew=3, zorder=5)
    ax.axhline(1.0, color=C.gray, lw=1, ls=":")
    ax.set(
        xlim=(0, 12),
        ylim=(0, 1.85),
        xlabel="time [s]",
        ylabel="output for a unit step",
        title="The same speed, four amounts of damping",
    )
    ax.legend(loc="upper right", ncol=2)

    theta = np.linspace(np.pi / 2, 3 * np.pi / 2, 200)
    plane.plot(
        OMEGA_N * np.cos(theta), OMEGA_N * np.sin(theta), color=C.gray, lw=1.2, ls="--"
    )
    for zeta in (0.3, 0.7):
        angle = np.arccos(zeta)
        for sign in (1, -1):
            plane.plot(
                [0, -3 * np.cos(angle)],
                [0, sign * 3 * np.sin(angle)],
                color=C.gray,
                lw=1,
            )
    plane.text(-1.15, 2.95, "0.3", color=C.gray, ha="center")
    plane.text(-2.45, 2.3, "0.7", color=C.gray, ha="center")
    plane.text(-2.2, -2.75, r"circle: $\omega_n$ = 2 rad/s", color=C.gray, ha="right")
    plane.axhline(0, color=C.gray, lw=0.8)
    plane.axvline(0, color=C.ink, lw=1.2)
    plane.set(
        xlim=(-8, 0.8),
        ylim=(-3.4, 3.4),
        xlabel="real part [1/s]",
        ylabel="imaginary part [rad/s]",
        title="Where their poles lie",
    )
    fig.tight_layout()
    return fig


def plot_specifications(results):
    """One response with its specifications marked, and the settling-time staircase."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8), width_ratios=[1.35, 1])
    zeta = ANNOTATED_ZETA
    t, y, m = (results[zeta][key] for key in ("t", "y", "metrics"))
    ax.axhspan(1 - SETTLING_BAND, 1 + SETTLING_BAND, color=C.light, zorder=0)
    ax.plot(t, y, color=C.blue)
    t10, t90 = _crossing_time(t, y, 0.1), _crossing_time(t, y, 0.9)
    ax.plot([t10, t90], [0.1, 0.9], "o", color=C.ink, zorder=5)
    both = {"arrowstyle": "<->", "color": C.orange, "lw": 1.8}
    both |= {"shrinkA": 0, "shrinkB": 0}
    ax.plot([t10, t10], [0, 0.1], [t90, t90], [0, 0.9], ls=":", color=C.gray, lw=1.2)
    ax.annotate("", (t10, 0.05), (t90, 0.05), arrowprops=both)
    ax.text(t90 + 0.12, 0.02, f"rise time {m['rise_time']:.2f} s", color=C.orange)
    tp, top = m["peak_time"], 1 + m["overshoot"]
    ax.annotate("", (tp, 1.0), (tp, top), arrowprops=both)
    ax.text(tp + 0.45, 1.3, f"overshoot {100 * m['overshoot']:.0f}%", color=C.orange)
    ts = m["settling_time"]
    ax.plot([ts, ts], [0, 1.02], ls=":", color=C.gray, lw=1.2)
    ax.annotate("", (0, 0.3), (ts, 0.3), arrowprops=both)
    ax.text(ts - 0.1, 0.35, f"settling time {ts:.2f} s", color=C.orange, ha="right")
    ax.text(9.9, 1.05, "2% band", color=C.gray, ha="right")
    ax.set(
        xlim=(0, 10),
        ylim=(0, 1.5),
        xlabel="time [s]",
        ylabel="output for a unit step",
        title=rf"What is read from a step response ($\zeta$ = {zeta})",
    )

    ratios = np.linspace(0.2, 1.0, 321)
    time = np.linspace(0, 30, 6001)  # omega_n t
    measured = [
        step_metrics(*step_response(z, 1.0, time[-1], time.size))["settling_time"]
        for z in ratios
    ]
    bx.plot(ratios, measured, color=C.blue, label="measured")
    bx.plot(ratios, 4 / ratios, color=C.orange, ls="--", label=r"$4/\zeta$")
    best = int(np.argmin(measured))
    bx.plot(ratios[best], measured[best], "o", color=C.ink, zorder=5)
    bx.annotate(
        rf"fastest: $\zeta$ = {ratios[best]:.2f}",
        (ratios[best], measured[best]),
        (0.62, 1.3),
        arrowprops={"arrowstyle": "-", "color": C.gray},
    )
    bx.set(
        xlim=(0.2, 1),
        ylim=(0, 21),
        xlabel=r"damping ratio $\zeta$",
        ylabel=r"settling time $\times\ \omega_n$",
        title="Settling time moves in jumps",
    )
    bx.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_tank():
    """The tank: outflow curve with its tangent, and two inflow steps."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8), width_ratios=[1, 1.3])
    h = np.linspace(0, 2, 300)
    valve = TANK_FLOW / np.sqrt(TANK_LEVEL)
    tangent = TANK_FLOW + (h - TANK_LEVEL) / tank_resistance()
    ax.plot(h, 1e3 * valve * np.sqrt(h), color=C.blue, label="valve")
    ax.plot(h, 1e3 * tangent, color=C.orange, ls="--", label="tangent")
    ax.plot(TANK_LEVEL, 1e3 * TANK_FLOW, "o", color=C.ink, zorder=5)
    ax.set(
        xlim=(0, 2),
        ylim=(0, 16),
        xlabel="level [m]",
        ylabel="outflow [L/s]",
        title="A straight line for a curve",
    )
    ax.legend(loc="lower right")
    t = np.linspace(0, 1500, 601)
    for change, y_text in ((0.1, 1.27), (-0.5, 0.42)):
        exact, linear = tank_step(change * TANK_FLOW, t)
        label = change > 0
        bx.plot(t, exact, color=C.blue, label="exact" if label else None)
        bx.plot(t, linear, color=C.orange, ls="--", label="linear" if label else None)
        bx.text(1480, y_text, f"inflow {100 * change:+.0f}%", ha="right")
    bx.set(
        xlim=(0, 1500),
        ylim=(0, 1.6),
        xlabel="time [s]",
        ylabel="level [m]",
        title="Good for a small step, wrong for a large one",
    )
    bx.legend(loc="upper left", ncol=2)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    results = {}
    print(f"Second-order system, wn = {OMEGA_N} rad/s")
    print(
        " zeta   t_r (s)  t_p (s)  t_p formula  M_p (%)  M_p formula  t_s (s)  4/|Re p|"
    )
    for zeta in ZETAS:
        t, y = step_response(zeta)
        m = step_metrics(t, y)
        results[zeta] = {"t": t, "y": y, "metrics": m}
        tp_f = peak_time_formula(zeta) if zeta < 1 else np.nan
        print(
            f" {zeta:4.1f}  {m['rise_time']:7.3f}  {m['peak_time']:7.3f}  {tp_f:11.3f}"
            f"  {100 * m['overshoot']:7.2f}  {100 * overshoot_formula([zeta])[0]:11.2f}"
            f"  {m['settling_time']:7.3f}  {settling_time_estimate(zeta):11.3f}"
        )

    print(f"tank: R = {tank_resistance():.0f} s/m^2")
    for change in (0.1, -0.5):
        exact, linear = tank_step(change * TANK_FLOW, np.array([0.0, 200.0, 5000.0]))
        print(
            f"  inflow {100 * change:+.0f} %: level after 200 s {exact[1]:.3f} m "
            f"(linear {linear[1]:.3f}), final {exact[2]:.3f} m (linear {linear[2]:.3f})"
        )

    finish_figures(
        {
            "control_second_order_response.png": make_figure(results),
            "step_specifications.png": plot_specifications(results),
            "tank_linearization.png": plot_tank(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
