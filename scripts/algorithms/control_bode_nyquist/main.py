"""Bode and Nyquist analysis of a tank level loop, with and without a transport delay.

A proportional controller drives a pump that fills a tank; the level is measured
by a sensor with a first-order lag, and in the second case the water also takes
a fixed time to travel down the supply pipe. The loop transfer function is

    L(s) = K / (s (tau_p s + 1) (tau_m s + 1)) * exp(-T s),  K = Kc k_q / A.

The script computes the Bode magnitude and phase with their straight-line
asymptotes, the gain and phase margins from the Bode data, the Nyquist plot with
its crossing of the negative real axis, the number of encirclements of -1 along
the full Nyquist contour, the sensitivity functions S and T, and the closed-loop
level response to a step in the set-point.

Three further cases illustrate the feedback note: an amplifier whose gain drifts,
a draw-off step on the tank under proportional and proportional-integral
control, and lead and lag compensation of a position servo 4 / (s (s + 2)).
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

TANK_AREA = 1.0  # A, tank cross-section (m^2)
PUMP_GAIN = 0.05  # k_q, pump flow per volt of command (m^3/(s V))
PUMP_TIME_CONSTANT = 2.0  # tau_p, pump and motor lag (s)
SENSOR_TIME_CONSTANT = 0.5  # tau_m, level-sensor lag (s)
CONTROLLER_GAIN = 10.0  # Kc, proportional gain (V/m)
DELAY = 1.0  # T, transport delay in the supply pipe (s)
OMEGA = np.logspace(-2, 2, 4000)  # frequency grid (rad/s)
T_SIM, DT = 60.0, 0.005  # closed-loop simulation length and step (s)
DRAW_OFF = 0.005  # extra outflow of the tank in the disturbance case (m^3/s)
INTEGRAL_TIME = 20.0  # Ti of the PI level controller (s)

SERVO = ((4.0,), (1.0, 2.0, 0.0))  # G(s) = 4 / (s (s + 2)), position servo
SERVO_GAIN = 10.0  # Kc for a velocity error constant of 20 1/s
PHASE_MARGIN = 45.0  # required phase margin (deg)
LEAD_ALLOWANCE = 12.0  # extra lead for the shift of the crossover (deg)
LAG_ALLOWANCE = 5.0  # phase that the lag network still costs (deg)


def loop_gain(kc=CONTROLLER_GAIN):
    """K = Kc k_q / A, the gain of the integrating loop (1/s)."""
    return kc * PUMP_GAIN / TANK_AREA


def loop_response(omega, delay=0.0, k=None):
    """L(j omega) of the level loop."""
    k = loop_gain() if k is None else k
    s = 1j * np.asarray(omega, dtype=float)
    return (
        k
        / (s * (PUMP_TIME_CONSTANT * s + 1) * (SENSOR_TIME_CONSTANT * s + 1))
        * np.exp(-delay * s)
    )


def phase_deg(omega, delay=0.0):
    """Continuous (unwrapped) phase of L(j omega) in degrees."""
    omega = np.asarray(omega, dtype=float)
    return -90.0 - np.degrees(
        np.arctan(PUMP_TIME_CONSTANT * omega)
        + np.arctan(SENSOR_TIME_CONSTANT * omega)
        + delay * omega
    )


def magnitude_asymptote_db(omega, k=None):
    """Straight-line Bode magnitude: -20 dB/dec, then -40, then -60."""
    k = loop_gain() if k is None else k
    omega = np.asarray(omega, dtype=float)
    mag = 20 * np.log10(k / omega)
    for tau in (PUMP_TIME_CONSTANT, SENSOR_TIME_CONSTANT):
        mag -= 20 * np.log10(np.maximum(1.0, tau * omega))
    return mag


def phase_asymptote_deg(omega, delay=0.0):
    """Straight-line phase: each lag goes from 0 to -90 deg over 0.1/tau .. 10/tau."""
    omega = np.asarray(omega, dtype=float)
    phase = -90.0 * np.ones_like(omega)
    for tau in (PUMP_TIME_CONSTANT, SENSOR_TIME_CONSTANT):
        x = np.clip(np.log10(omega * tau) + 1.0, 0.0, 2.0)  # 0 .. 2 decades
        phase -= 45.0 * x
    return phase - np.degrees(delay * omega)


def bode_margins(delay=0.0, k=None):
    """Gain and phase margins from the magnitude and phase functions.

    Returns a dict with the gain crossover w_gc, phase margin PM (deg), phase
    crossover w_pc, gain margin GM (ratio and dB) and the delay margin PM / w_gc.
    """
    k = loop_gain() if k is None else k

    def mag_minus_one(w):
        return abs(loop_response(w, delay, k)) - 1.0

    w_gc = brentq(mag_minus_one, 1e-4, 1e3)
    pm = 180.0 + phase_deg(w_gc, delay)
    w_pc = brentq(lambda w: phase_deg(w, delay) + 180.0, 1e-4, 1e3)
    gm = 1.0 / abs(loop_response(w_pc, delay, k))
    return {
        "w_gc": w_gc,
        "pm": pm,
        "w_pc": w_pc,
        "gm": gm,
        "gm_db": 20 * np.log10(gm),
        "delay_margin": np.radians(pm) / w_gc,
    }


def nyquist_real_axis_crossing(delay=0.0, k=None, omega=None):
    """First crossing of the negative real axis of the Nyquist plot.

    Found independently of bode_margins: the sign change of Im L on a dense
    frequency grid is located by linear interpolation. Returns (omega, Re L).
    """
    omega = np.logspace(-3, 2, 200001) if omega is None else omega
    values = loop_response(omega, delay, k)
    im = values.imag
    idx = np.nonzero((im[:-1] < 0) & (im[1:] >= 0) & (values.real[:-1] < 0))[0][0]
    f = -im[idx] / (im[idx + 1] - im[idx])
    w = omega[idx] + f * (omega[idx + 1] - omega[idx])
    re = values.real[idx] + f * (values.real[idx + 1] - values.real[idx])
    return w, re


def nyquist_unit_circle_crossing(delay=0.0, k=None, omega=None):
    """Point where |L| = 1 on the Nyquist plot; returns (omega, L)."""
    omega = np.logspace(-3, 2, 200001) if omega is None else omega
    values = loop_response(omega, delay, k)
    mag = np.abs(values)
    idx = np.nonzero((mag[:-1] >= 1.0) & (mag[1:] < 1.0))[0][0]
    return omega[idx], values[idx]


def clockwise_encirclements(delay=0.0, k=None, eps=1e-4, radius=1e4, n=200001):
    """Clockwise encirclements N of -1 by L(s) along the full Nyquist contour.

    The contour runs up the imaginary axis from j eps to j radius, around the
    large semicircle, up from -j radius to -j eps and around the pole at the
    origin on a small semicircle into the right half-plane.
    """
    k = loop_gain() if k is None else k

    def loop(s):
        return (
            k
            / (s * (PUMP_TIME_CONSTANT * s + 1) * (SENSOR_TIME_CONSTANT * s + 1))
            * np.exp(-delay * s)
        )

    w = np.geomspace(eps, radius, n)
    theta_big = np.linspace(np.pi / 2, -np.pi / 2, 2001)
    theta_small = np.linspace(-np.pi / 2, np.pi / 2, 2001)
    contour = np.concatenate(
        (
            1j * w,
            radius * np.exp(1j * theta_big),
            -1j * w[::-1],
            eps * np.exp(1j * theta_small),
        )
    )
    phase = np.unwrap(np.angle(1.0 + loop(contour)))
    winding = (phase[-1] - phase[0]) / (2 * np.pi)  # counter-clockwise turns
    return int(round(-winding))


def sensitivities(omega, delay=0.0):
    """|S| and |T| on the frequency grid."""
    loop = loop_response(omega, delay)
    s = 1.0 / (1.0 + loop)
    return np.abs(s), np.abs(loop * s)


def simulate_step(delay=0.0, kc=CONTROLLER_GAIN, t_end=T_SIM, dt=DT, setpoint=1.0):
    """Closed-loop level response to a set-point step (RK4 with a delay buffer).

    States: level h (m), pump flow q (m^3/s), measured level y (m). The pump
    command is u = Kc (r - y); the flow reaching the tank is q(t - T).
    """
    n = int(round(t_end / dt))
    lag = int(round(delay / dt))
    q_hist = np.zeros(n + lag + 1)  # q_hist[i + lag] is q at step i
    h = q = y = 0.0
    t = np.arange(n + 1) * dt
    level = np.zeros(n + 1)

    def rhs(state, q_in, u):
        h_, q_, y_ = state
        return np.array(
            [
                q_in / TANK_AREA,
                (PUMP_GAIN * u - q_) / PUMP_TIME_CONSTANT,
                (h_ - y_) / SENSOR_TIME_CONSTANT,
            ]
        )

    state = np.array([h, q, y])
    for i in range(n):
        q_hist[i + lag] = state[1]
        q_in = q_hist[i]  # delayed flow, held over the step
        u = kc * (setpoint - state[2])
        k1 = rhs(state, q_in, u)
        k2 = rhs(state + 0.5 * dt * k1, q_in, u)
        k3 = rhs(state + 0.5 * dt * k2, q_in, u)
        k4 = rhs(state + dt * k3, q_in, u)
        state = state + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        level[i + 1] = state[0]
    return t, level


def simulate_draw_off(ti=np.inf, kc=CONTROLLER_GAIN, t_end=120.0, n=2401):
    """Level change (m) and pump flow change (m^3/s) after a step in the draw-off.

    PI control u = Kc (e + int(e) / Ti) on the measured level, no pipe delay.
    States: level, pump flow, measured level, integral of the error.
    """
    a = np.array(
        [
            [0, 1 / TANK_AREA, 0, 0],
            [0, -1, -PUMP_GAIN * kc, PUMP_GAIN * kc / ti],
            [1 / SENSOR_TIME_CONSTANT, 0, -1 / SENSOR_TIME_CONSTANT, 0],
            [0, 0, -1, 0],
        ]
    )
    a[1] /= PUMP_TIME_CONSTANT
    b = np.array([[-1 / TANK_AREA], [0], [0], [0]])
    c = np.array([[1.0, 0, 0, 0], [0, 1.0, 0, 0]])
    t = np.linspace(0, t_end, n)
    system = signal.StateSpace(a, b, c, np.zeros((2, 1)))
    y = signal.lsim(system, np.full(n, DRAW_OFF), t)[1]
    return t, y[:, 0], y[:, 1]


def closed_loop_gain(gain, feedback):
    """Gain A / (1 + A H) of an amplifier A with a fraction H of its output fed back."""
    return gain / (1.0 + gain * feedback)


def rational_response(omega, num, den):
    """Frequency response of a rational transfer function at omega (rad/s)."""
    s = 1j * np.asarray(omega, dtype=float)
    return np.polyval(num, s) / np.polyval(den, s)


def servo_margin(num, den):
    """Gain crossover (rad/s) and phase margin (deg) of a servo loop with one integrator.

    The phase is unwrapped from -90 deg at low frequency.
    """
    w = brentq(lambda x: abs(rational_response(x, num, den)) - 1, 1e-4, 1e4)
    grid = np.geomspace(1e-5, w, 4000)
    phase = np.unwrap(np.angle(rational_response(grid, num, den)))
    return w, 180.0 + np.degrees(phase[-1])


def lead_design(margin=PHASE_MARGIN, allowance=LEAD_ALLOWANCE):
    """Lead network Kc (T s + 1) / (alpha T s + 1) for the servo: (alpha, T, num, den).

    num and den are the compensated loop.
    """
    num, den = SERVO_GAIN * np.asarray(SERVO[0]), np.asarray(SERVO[1])
    phi = np.radians(margin - servo_margin(num, den)[1] + allowance)
    alpha = (1 - np.sin(phi)) / (1 + np.sin(phi))
    w = brentq(
        lambda x: abs(rational_response(x, num, den)) - np.sqrt(alpha), 1e-3, 1e3
    )
    time = 1 / (w * np.sqrt(alpha))
    return alpha, time, np.polymul(num, [time, 1]), np.polymul(den, [alpha * time, 1])


def lag_design(margin=PHASE_MARGIN, allowance=LAG_ALLOWANCE):
    """Lag network Kc (T s + 1) / (beta T s + 1) for the servo: (beta, T, num, den)."""
    num, den = SERVO_GAIN * np.asarray(SERVO[0]), np.asarray(SERVO[1])
    # phase of the servo: -90 deg - atan(w / 2) = -180 deg + margin + allowance
    w = 2.0 * np.tan(np.radians(90.0 - margin - allowance))
    beta = abs(rational_response(w, num, den))
    time = 10.0 / w
    return beta, time, np.polymul(num, [time, 1]), np.polymul(den, [beta * time, 1])


def servo_step(num, den, t):
    """Response of the servo with unity feedback to a unit step."""
    return signal.step((num, np.polyadd(den, num)), T=t)[1]


def margin_arrow(ax, x, y0, y1, color):
    """Vertical double arrow from y0 to y1 at x."""
    style = {"arrowstyle": "<->", "color": color, "lw": 2, "mutation_scale": 14}
    ax.annotate("", (x, y0), (x, y1), arrowprops=style | {"shrinkA": 0, "shrinkB": 0})


def plot_sines():
    """The delayed loop, cut open and driven with a slow and a fast sine."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.3), sharey=True)
    for ax, w, title in zip(
        axes,
        (0.2, 0.8),
        ("Slow: it comes back larger", "Fast: smaller, and upside down"),
    ):
        t = np.linspace(0, 4 * np.pi / w, 600)
        response = loop_response(w, DELAY)
        out = abs(response) * np.sin(w * t + np.angle(response))
        ax.plot(t, np.sin(w * t), color=C.gray, ls="--", label="what goes in")
        ax.plot(t, out, color=C.blue, label="what comes back")
        ax.axhline(0, color=C.gray, lw=0.8)
        ax.set(xlabel="time [s]", title=f"{title} ({w} rad/s)", xlim=(0, t[-1]))
    axes[0].set(ylabel="amplitude", ylim=(-2.6, 3.4))
    axes[0].legend(loc="upper right", ncol=2)
    fig.tight_layout()
    return fig


def make_bode_nyquist_figure(cases):
    """Bode magnitude and phase on the left, the same data as a Nyquist curve on the right."""
    fig = plt.figure(figsize=(13, 7.6))
    grid = fig.add_gridspec(2, 2, width_ratios=(1.15, 1.0))
    ax_m = fig.add_subplot(grid[0, 0])
    ax_p = fig.add_subplot(grid[1, 0], sharex=ax_m)
    ax_n = fig.add_subplot(grid[:, 1])
    colors = (C.blue, C.orange)

    asymptote = magnitude_asymptote_db(OMEGA)
    ax_m.semilogx(OMEGA, asymptote, ":", color=C.gray, label="straight lines")
    mag = 20 * np.log10(np.abs(loop_response(OMEGA)))
    ax_m.semilogx(OMEGA, mag, color=C.blue, label="both loops")
    for (label, delay, m), color in zip(cases, colors):
        ax_p.semilogx(OMEGA, phase_deg(OMEGA, delay), color=color, label=label)
        margin_arrow(ax_m, m["w_pc"], 0, -m["gm_db"], color)
        margin_arrow(ax_p, m["w_gc"], -180, -180 + m["pm"], color)
    for m, x, y, ha, color in (
        (cases[0][2], 1.12, 5, "left", C.blue),
        (cases[1][2], 0.95, -14, "right", C.orange),
    ):
        ax_m.text(m["w_pc"] * x, y, f"{m['gm_db']:.1f} dB", color=color, ha=ha)
    ax_p.text(0.44, -134, f"{cases[0][2]['pm']:.0f}°", color=C.blue)
    ax_p.text(0.35, -205, f"{cases[1][2]['pm']:.0f}°", color=C.orange, ha="right")
    ax_m.axhline(0, color=C.ink, lw=1)
    ax_p.axhline(-180, color=C.ink, lw=1)
    ax_m.set(ylim=(-60, 40), xlim=(0.02, 20), ylabel="|L| [dB]")
    ax_m.set_title("The delay does not show in the magnitude ...")
    ax_p.set(ylim=(-300, -80), ylabel="phase of L [deg]", xlabel="frequency [rad/s]")
    ax_p.set_title("... only in the phase")
    ax_m.legend(loc="lower left")
    ax_p.legend(loc="lower left")

    w = np.logspace(-1.5, 2, 6000)
    circle = np.exp(1j * np.linspace(0, 2 * np.pi, 400))
    ax_n.plot(circle.real, circle.imag, color=C.gray, lw=1, ls="--")
    for (label, delay, _), color in zip(cases, colors):
        values = loop_response(w, delay)
        ax_n.plot(values.real, values.imag, color=color, label=label)
        _, l_gc = nyquist_unit_circle_crossing(delay)
        ax_n.plot([0, l_gc.real], [0, l_gc.imag], color=color, lw=1)
        ax_n.plot(l_gc.real, l_gc.imag, "s", color=color, ms=8)
        _, re_c = nyquist_real_axis_crossing(delay)
        ax_n.plot(re_c, 0, "o", color=color, ms=9)
        ax_n.text(re_c, 0.09, f"{re_c:.2f}", color=color, ha="center")
    ax_n.plot(-1, 0, "X", color=C.red, ms=13, zorder=5)
    ax_n.text(-1.07, 0.07, "$-1$", color=C.red, ha="right", size=15)
    ax_n.axhline(0, color=C.gray, lw=0.8)
    ax_n.axvline(0, color=C.gray, lw=0.8)
    ax_n.set(
        xlim=(-1.8, 1.1),
        ylim=(-1.7, 1.1),
        aspect="equal",
        xlabel="real part of L",
        ylabel="imaginary part of L",
        title="The same loops as curves in the plane",
    )
    ax_n.legend(loc="lower right")
    fig.tight_layout()
    return fig


def make_sensitivity_figure(cases):
    """Peak of |S| with and without delay, and the matching step responses."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.7))
    for (label, delay, _), color in zip(cases, (C.blue, C.orange)):
        s_mag, _ = sensitivities(OMEGA, delay)
        ax.loglog(OMEGA, s_mag, color=color, label=label)
        i = np.argmax(s_mag)
        ax.plot(OMEGA[i], s_mag[i], "o", color=color, zorder=5)
        ax.text(OMEGA[i] * 1.25, s_mag[i], f"{s_mag[i]:.2f}", color=color)
        bx.plot(*simulate_step(delay), color=color, label=label)
    ax.axhline(1, color=C.ink, lw=1)
    ax.text(0.011, 1.12, "amplified", color=C.gray)
    ax.text(0.011, 0.75, "attenuated", color=C.gray)
    ax.set(
        xlim=(0.01, 20),
        ylim=(0.02, 8),
        xlabel="frequency [rad/s]",
        ylabel="|S|, effect of the feedback",
        title="Near crossover feedback makes it worse",
    )
    ax.legend(loc="lower right")
    bx.axhline(1.0, color=C.gray, lw=1, ls=":")
    bx.set(
        xlim=(0, T_SIM),
        ylim=(0, 1.8),
        xlabel="time [s]",
        ylabel="tank level [m]",
        title="One second of pipe, and the level swings",
    )
    bx.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_amplifier():
    """Gain with feedback against the gain of the amplifier inside."""
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    a = np.logspace(1, 5, 300)
    ax.loglog(a, a, color=C.gray, ls="--", label="no feedback")
    for h, color in ((0.01, C.blue), (0.1, C.aqua)):
        ax.loglog(a, closed_loop_gain(a, h), color=color, label=f"feedback of {h:g}")
    for gain in (1e4, 5e3):
        ax.plot(gain, closed_loop_gain(gain, 0.01), "o", color=C.blue, zorder=5)
        ax.plot(gain, gain, "o", color=C.gray, zorder=5)
    ax.set(
        xlim=(10, 1e5),
        ylim=(5, 1e5),
        xlabel="gain of the amplifier",
        ylabel="gain from input to output",
        title="Feedback trades gain for constancy",
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_draw_off():
    """Level and pump flow after someone opens a tap: P and PI control."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.4))
    for ti, color, label in (
        (np.inf, C.orange, "proportional"),
        (INTEGRAL_TIME, C.blue, "proportional + integral"),
    ):
        t, level, flow = simulate_draw_off(ti)
        ax.plot(t, 1e3 * level, color=color, label=label)
        bx.plot(t, 1e3 * flow, color=color, label=label)
    ax.axhline(0, color=C.gray, lw=1, ls=":")
    bx.axhline(1e3 * DRAW_OFF, color=C.gray, lw=1, ls=":")
    ax.set(
        xlim=(0, 120),
        ylim=(-20, 5),
        xlabel="time since the tap was opened [s]",
        ylabel="change of level [mm]",
        title="Proportional control leaves 10 mm missing",
    )
    bx.set(
        xlim=(0, 120),
        ylim=(0, 8),
        xlabel="time since the tap was opened [s]",
        ylabel="extra pump flow [L/s]",
        title="Both must end at the extra 5 L/s",
    )
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_compensation():
    """Phase of the servo loop and its step response: gain alone, lead, lag."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.9))
    w, t = np.geomspace(0.02, 200, 2000), np.linspace(0, 6, 1201)
    plain = (SERVO_GAIN * np.asarray(SERVO[0]), np.asarray(SERVO[1]))
    for (num, den), color, label in (
        (plain, C.red, "gain only"),
        (lead_design()[2:], C.blue, "lead"),
        (lag_design()[2:], C.orange, "lag"),
    ):
        phase = np.degrees(np.unwrap(np.angle(rational_response(w, num, den))))
        ax.semilogx(w, phase, color=color, label=label)
        w_gc, margin = servo_margin(num, den)
        ax.plot(w_gc, margin - 180, "o", color=color, ms=9, zorder=5)
        ax.text(w_gc * 1.18, margin - 178, f"{margin:.0f}°", color=color)
        bx.plot(t, servo_step(num, den, t), color=color, label=label)
    ax.axhline(-180, color=C.ink, lw=1)
    ax.set(
        xlim=(0.02, 200),
        ylim=(-185, -85),
        xlabel="frequency [rad/s]",
        ylabel="phase of L [deg]",
        title="Phase margin at crossover (dots)",
    )
    ax.legend(loc="lower left")
    bx.axhline(1, color=C.gray, lw=1, ls=":")
    bx.set(
        xlim=(0, 6),
        ylim=(0, 1.75),
        xlabel="time [s]",
        ylabel="shaft angle for a unit step",
        title="Lead is fast, lag is slow, both are calm",
    )
    bx.legend(loc="lower right")
    fig.tight_layout()
    return fig


def analyse():
    cases = []
    for label, delay in (("no delay", 0.0), (f"delay T = {DELAY:g} s", DELAY)):
        cases.append((label, delay, bode_margins(delay)))
    return cases


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    cases = analyse()
    print(f"Loop gain K = Kc k_q / A = {loop_gain():.3f} 1/s")
    for label, delay, m in cases:
        w_c, re_c = nyquist_real_axis_crossing(delay)
        s_mag, _ = sensitivities(OMEGA, delay)
        t, level = simulate_step(delay)
        print(f"{label}:")
        print(
            f"  gain crossover {m['w_gc']:.4f} rad/s, PM = {m['pm']:.2f} deg,"
            f" delay margin = {m['delay_margin']:.3f} s"
        )
        print(
            f"  phase crossover {m['w_pc']:.4f} rad/s, GM = {m['gm']:.3f}"
            f" ({m['gm_db']:.2f} dB)"
        )
        print(
            f"  Nyquist crossing at omega = {w_c:.4f}, Re L = {re_c:.4f},"
            f" -1/Re L = {-1 / re_c:.3f}"
        )
        print(
            f"  clockwise encirclements of -1: N = {clockwise_encirclements(delay)},"
            f" with gain x{1.2 * m['gm']:.2f}: N ="
            f" {clockwise_encirclements(delay, k=1.2 * m['gm'] * loop_gain())}"
        )
        print(
            f"  M_s = {s_mag.max():.3f}, step overshoot = {100 * (level.max() - 1):.1f} %"
        )

    print("servo 4 / (s (s + 2)) with Kc = 10:")
    alpha, lead_time, *lead = lead_design()
    beta, lag_time, *lag = lag_design()
    plain = (SERVO_GAIN * np.asarray(SERVO[0]), np.asarray(SERVO[1]))
    t = np.linspace(0, 40, 40001)
    for label, loop in (("gain only", plain), ("lead", lead), ("lag", lag)):
        w_gc, margin = servo_margin(*loop)
        y = servo_step(*loop, t)
        settled = t[np.nonzero(np.abs(y - 1) > 0.02)[0][-1] + 1]
        print(
            f"  {label:9s} crossover {w_gc:.2f} rad/s, PM {margin:.1f} deg,"
            f" overshoot {100 * (y.max() - 1):.0f} %, settles in {settled:.2f} s"
        )
    print(f"  lead: alpha = {alpha:.3f}, T = {lead_time:.3f} s", end="; ")
    print(f"lag: beta = {beta:.2f}, T = {lag_time:.2f} s")
    for ti in (np.inf, INTEGRAL_TIME):
        _, level, flow = simulate_draw_off(ti, t_end=400.0, n=8001)
        print(
            f"draw-off, Ti = {ti:g} s: largest drop {-1e3 * level.min():.1f} mm,"
            f" final {-1e3 * level[-1]:.2f} mm, final pump flow {1e3 * flow[-1]:.2f} L/s"
        )

    figures = {
        "control_bode_nyquist.png": make_bode_nyquist_figure(cases),
        "control_sensitivity.png": make_sensitivity_figure(cases),
        "frequency_response_sines.png": plot_sines(),
        "amplifier_feedback.png": plot_amplifier(),
        "tank_draw_off.png": plot_draw_off(),
        "lead_lag_design.png": plot_compensation(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
