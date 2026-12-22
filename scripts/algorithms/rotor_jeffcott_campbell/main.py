"""Jeffcott rotor unbalance response and the Campbell diagram of an overhung rotor.

The Jeffcott rotor is a point disk of mass m on a massless shaft of lateral
stiffness k with viscous damping c and mass eccentricity e. In the complex
whirl coordinate z = x + i y its equation of motion is
m z'' + c z' + k z = m e Omega^2 exp(i Omega t). The script plots the
steady-state whirl amplitude |z|/e and the phase lag between the heavy spot and
the displacement against Omega/omega_n for several damping ratios, and checks
the formula at a set of speeds by integrating the equation of motion in time
until the transient has decayed. It also draws the bent shaft and its heavy spot
below, at and above the critical speed, and integrates a run-up through the
critical speed at two rates.

The second part is a rigid disk at the free end of a cantilever shaft, with
translation and tilt coupled through the shaft flexibility and the gyroscopic
moment I_p Omega acting on the tilt. The forward and backward whirl frequencies
are the real roots of a quartic at each speed; plotted against speed they form
the Campbell diagram, and its intersections with the synchronous (1X) line are
the critical speeds, which the script also finds in closed form. A last figure
shows single-plane balancing from two vibration measurements.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Jeffcott rotor (non-dimensional: omega_n = 1, e = 1).
DAMPING_RATIOS = (0.05, 0.1, 0.2, 0.5)  # zeta = c / (2 sqrt(k m))
CHECK_ZETA = 0.1  # damping ratio of the time-integration check
CHECK_SPEEDS = (0.3, 0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.3, 1.6, 2.0, 2.6)

# Overhung rotor: steel disk at the free end of a steel cantilever shaft.
YOUNGS_MODULUS = 200e9  # E (Pa)
DENSITY = 7850.0  # rho (kg/m^3)
SHAFT_DIAMETER = 0.020  # (m)
SHAFT_LENGTH = 0.10  # bearing to disk (m)
DISK_RADIUS = 0.15  # (m)
DISK_THICKNESS = 0.030  # (m)
MAX_RPM = 15000.0  # speed range of the Campbell diagram (rev/min)

# Disk at mid-span of a simply supported shaft (worked example).
MIDSPAN = {"span": 0.6, "diameter": 0.025, "mass": 15.0, "e": 20e-6, "zeta": 0.02}

# Single-plane balancing: measured vibration (um) and trial mass (g).
VIBRATION_BEFORE = 80 * np.exp(1j * np.radians(30))
VIBRATION_TRIAL = 50 * np.exp(1j * np.radians(120))
TRIAL_MASS = 10.0 + 0j


def unbalance_response(speed_ratio, zeta):
    """Steady whirl amplitude |z|/e and phase lag (rad) of the Jeffcott rotor.

    |z|/e = s^2 / sqrt((1 - s^2)^2 + (2 zeta s)^2), phase = atan2(2 zeta s, 1 - s^2),
    with s = Omega / omega_n.
    """
    s = np.asarray(speed_ratio, dtype=float)
    amplitude = s**2 / np.sqrt((1 - s**2) ** 2 + (2 * zeta * s) ** 2)
    phase = np.arctan2(2 * zeta * s, 1 - s**2)
    return amplitude, phase


def peak_response(zeta):
    """Speed ratio and amplitude of the unbalance-response peak (zeta < 1/sqrt 2)."""
    s_peak = 1.0 / np.sqrt(1 - 2 * zeta**2)
    return s_peak, 1.0 / (2 * zeta * np.sqrt(1 - zeta**2))


def integrate_response(speed_ratio, zeta, periods_settle=None):
    """Integrate z'' + 2 zeta z' + z = s^2 exp(i s t) from rest (omega_n = 1, e = 1).

    Returns the amplitude and phase lag of the last few whirl periods, after
    the free vibration has decayed below 1e-6 of its initial size.
    """
    s = speed_ratio
    t_settle = 14.0 / zeta  # exp(-zeta t) < 1e-6
    period = 2 * np.pi / s
    t_end = t_settle + 3 * period

    def rhs(t, y):
        x, vx, yy, vy = y
        fx, fy = s**2 * np.cos(s * t), s**2 * np.sin(s * t)
        return [vx, fx - 2 * zeta * vx - x, vy, fy - 2 * zeta * vy - yy]

    t_eval = np.linspace(t_end - 2 * period, t_end, 400)
    sol = solve_ivp(rhs, (0.0, t_end), [0.0] * 4, t_eval=t_eval, rtol=1e-9, atol=1e-11)
    z = sol.y[0] + 1j * sol.y[2]
    amplitude = np.abs(z).mean()
    # Phase lag of z behind the heavy spot exp(i s t).
    lag = np.angle(np.exp(1j * s * sol.t) / z).mean()
    return amplitude, lag


def overhung_rotor():
    """Mass, inertias and the 2 x 2 stiffness matrix of the overhung disk.

    Coordinates: disk translation and tilt. The flexibility matrix of a
    cantilever loaded at its tip is [[L^3/3, L^2/2], [L^2/2, L]] / (E I).
    """
    second_moment = np.pi * SHAFT_DIAMETER**4 / 64
    ei = YOUNGS_MODULUS * second_moment
    length = SHAFT_LENGTH
    flex = np.array([[length**3 / 3, length**2 / 2], [length**2 / 2, length]]) / ei
    stiffness = np.linalg.inv(flex)
    mass = DENSITY * np.pi * DISK_RADIUS**2 * DISK_THICKNESS
    i_polar = 0.5 * mass * DISK_RADIUS**2
    i_diam = mass * (3 * DISK_RADIUS**2 + DISK_THICKNESS**2) / 12
    return mass, i_polar, i_diam, stiffness


def whirl_frequencies(spin, mass, i_polar, i_diam, stiffness):
    """Whirl frequencies (rad/s) at spin speed Omega (rad/s).

    With z = A exp(i lambda t) the characteristic equation is
    (k11 - m lambda^2)(k22 - I_d lambda^2 + I_p Omega lambda) - k12^2 = 0.
    Returns the four real roots sorted ascending: two backward (negative)
    and two forward (positive).
    """
    k11, k12, k22 = stiffness[0, 0], stiffness[0, 1], stiffness[1, 1]
    coeffs = [
        mass * i_diam,
        -mass * i_polar * spin,
        -(mass * k22 + i_diam * k11),
        k11 * i_polar * spin,
        k11 * k22 - k12**2,
    ]
    roots = np.roots(coeffs)
    return np.sort(roots.real)


def critical_speeds(mass, i_polar, i_diam, stiffness, direction=+1):
    """Spin speeds (rad/s) where a whirl frequency equals direction * Omega.

    Setting lambda = +Omega (forward) or -Omega (backward) in the characteristic
    equation gives m (I_d - d I_p) W^2 - (m k22 + (I_d - d I_p) k11) W + det K = 0
    with W = Omega^2 and d = direction. Only positive W are returned.
    """
    k11, k22 = stiffness[0, 0], stiffness[1, 1]
    i_eff = i_diam - direction * i_polar
    roots = np.roots(
        [mass * i_eff, -(mass * k22 + i_eff * k11), np.linalg.det(stiffness)]
    )
    roots = roots.real[(np.abs(roots.imag) < 1e-9) & (roots.real > 0)]
    return np.sort(np.sqrt(roots))


def campbell_data(n=300):
    mass, i_polar, i_diam, stiffness = overhung_rotor()
    spins = np.linspace(0.0, MAX_RPM * 2 * np.pi / 60, n)
    freqs = np.array(
        [whirl_frequencies(w, mass, i_polar, i_diam, stiffness) for w in spins]
    )
    forward = critical_speeds(mass, i_polar, i_diam, stiffness, +1)
    backward = critical_speeds(mass, i_polar, i_diam, stiffness, -1)
    return spins, freqs, forward, backward


def midspan_critical_speed(data=None):
    """Critical speed sqrt(48 E I / (m L^3)) (rad/s) of a disk at mid-span."""
    d = MIDSPAN if data is None else data
    second_moment = np.pi * d["diameter"] ** 4 / 64
    stiffness = 48 * YOUNGS_MODULUS * second_moment / d["span"] ** 3
    return np.sqrt(stiffness / d["mass"])


def run_up(turns, zeta, s_end=2.0):
    """Whirl amplitude |z|/e while the speed rises linearly from 0 to s_end * omega_n.

    `turns` is the number of free-vibration periods the run-up takes. Returns
    the speed ratio and the amplitude.
    """
    duration = 2 * np.pi * turns
    rate = s_end / duration

    def rhs(t, y):
        z, v = y[0] + 1j * y[1], y[2] + 1j * y[3]
        s, angle = rate * t, 0.5 * rate * t**2
        # the mass centre is at z + e exp(i angle): speed and acceleration both count
        force = (s**2 - 1j * rate) * np.exp(1j * angle)
        a = force - 2 * zeta * v - z
        return [v.real, v.imag, a.real, a.imag]

    t = np.linspace(0, duration, 40 * int(turns))
    sol = solve_ivp(rhs, (0, duration), [0.0] * 4, t_eval=t, rtol=1e-8, atol=1e-10)
    return rate * t, np.hypot(sol.y[0], sol.y[1])


def balance(before=VIBRATION_BEFORE, trial=VIBRATION_TRIAL, mass=TRIAL_MASS):
    """Influence coefficient and correction mass from one trial run (complex numbers)."""
    alpha = (trial - before) / mass
    return alpha, -before / alpha


def make_figure(checks):
    """Amplitude and phase of the unbalance response."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8))
    s = np.linspace(0.0, 3.0, 1201)
    colors = (C.blue, C.orange, C.aqua, C.violet)
    for zeta, color in zip(DAMPING_RATIOS, colors, strict=True):
        amplitude, phase = unbalance_response(s, zeta)
        ax.plot(s, amplitude, color=color, label=rf"$\zeta$ = {zeta:g}")
        bx.plot(s, np.degrees(phase), color=color)
    s_chk, amp_chk, lag_chk = checks
    marks = {"ls": "", "marker": "o", "mfc": "none", "mec": C.ink, "ms": 7}
    ax.plot(s_chk, amp_chk, label="integrated in time", **marks)
    bx.plot(s_chk, np.degrees(lag_chk), **marks)
    ax.axhline(1, color=C.gray, lw=1, ls=":")
    ax.set(ylim=(0, 6), ylabel="whirl radius / eccentricity")
    ax.set_title("Large at the critical speed, then small")
    ax.legend(loc="upper right")
    bx.axhline(90, color=C.gray, lw=1, ls=":")
    bx.set(ylim=(0, 180), yticks=range(0, 181, 30))
    bx.set_ylabel("lag behind the heavy spot [deg]")
    bx.set_title("Every curve passes 90° at the critical speed")
    for axis in (ax, bx):
        axis.axvline(1, color=C.gray, lw=1, ls=":")
        axis.set(xlim=(0, 3), xlabel="speed / critical speed")
    fig.tight_layout()
    return fig


def plot_campbell(campbell):
    """Whirl frequencies of the overhung disk against speed."""
    fig, ax = plt.subplots(figsize=(9, 5.4))
    spins, freqs, forward, backward = campbell
    rpm, hertz = spins * 30 / np.pi, np.abs(freqs) / (2 * np.pi)
    ax.plot(rpm, hertz[:, 2], color=C.blue, label="whirling with the spin")
    ax.plot(rpm, hertz[:, 3], color=C.blue)
    ax.plot(rpm, hertz[:, 1], color=C.orange, ls="--", label="against the spin")
    ax.plot(rpm, hertz[:, 0], color=C.orange, ls="--")
    ax.plot(rpm, rpm / 60, color=C.ink, lw=1.4)
    ax.text(13300, 200, "once per turn", rotation=0, ha="center")
    for w in forward:
        ax.plot(w * 30 / np.pi, w / (2 * np.pi), "o", color=C.red, ms=10, zorder=5)
        ax.text(w * 30 / np.pi + 250, w / (2 * np.pi) - 21, f"{w * 30 / np.pi:.0f} rpm")
    for w in backward:
        ax.plot(w * 30 / np.pi, w / (2 * np.pi), "o", mfc="none", mec=C.gray, ms=9)
    ax.plot([0, 7800], [hertz[0, 2]] * 2, color=C.gray, ls=":", lw=1.2)
    ax.text(5200, hertz[0, 2] + 5, "frequency at rest", color=C.gray)
    ax.set(
        xlim=(0, MAX_RPM),
        ylim=(0, 450),
        xlabel="speed of the rotor [rpm]",
        ylabel="whirl frequency [Hz]",
        title="The spinning disk stiffens its own shaft",
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_orbits(zeta=0.25):
    """Where the heavy spot stands on the whirl circle, below, at and above critical."""
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.4))
    titles = (
        "Half: heavy spot outside",
        "Critical: a quarter turn",
        "Three times: inside",
    )
    circ = np.linspace(0, 2 * np.pi, 300)
    for ax, s, title in zip(axes, (0.5, 1.0, 3.0), titles, strict=True):
        amplitude, lag = unbalance_response(s, zeta)
        ax.plot(amplitude * np.cos(circ), amplitude * np.sin(circ), color=C.gray, lw=1)
        heavy = amplitude + np.exp(1j * lag)
        ax.plot([0, amplitude], [0, 0], color=C.blue, lw=3)
        ax.plot([amplitude, heavy.real], [0, heavy.imag], color=C.red, lw=3)
        ax.plot(0, 0, "+", color=C.ink, ms=14, mew=2)
        ax.plot(amplitude, 0, "o", color=C.blue, ms=10)
        ax.plot(heavy.real, heavy.imag, "o", color=C.red, ms=13)
        ax.set(xlim=(-2.4, 3.4), ylim=(-2.4, 2.4), aspect="equal", title=title)
        ax.axis("off")
    axes[0].text(0.45, -0.55, "shaft", color=C.blue, ha="center")
    axes[0].text(1.45, 0.75, "mass centre", color=C.red, ha="center")
    fig.tight_layout()
    return fig


def plot_run_up():
    """Whirl amplitude during a slow and a fast run-up through the critical speed."""
    fig, ax = plt.subplots(figsize=(9, 4.6))
    zeta = MIDSPAN["zeta"]
    s = np.linspace(0, 2, 2000)
    ax.plot(
        s,
        unbalance_response(s, zeta)[0],
        color=C.gray,
        ls="--",
        label="speed held constant",
    )
    for turns, color in ((400, C.orange), (40, C.blue)):
        ax.plot(*run_up(turns, zeta), color=color, label=f"up in {turns} vibrations")
    ax.set(
        xlim=(0, 2),
        ylim=(0, 27),
        xlabel="speed / critical speed",
        ylabel="whirl radius / eccentricity",
        title="Hurrying through leaves no time to build up",
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_balancing():
    """Vibration vectors before, with the trial mass, and the effect of the correction."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.2))
    v0, v1 = VIBRATION_BEFORE, VIBRATION_TRIAL
    _, correction = balance()

    def vector(axis, start, end, color, lw=3):
        axis.annotate(
            "",
            (end.real, end.imag),
            (start.real, start.imag),
            arrowprops={
                "arrowstyle": "-|>",
                "color": color,
                "lw": lw,
                "mutation_scale": 18,
                "shrinkA": 0,
                "shrinkB": 0,
            },
        )

    vector(ax, 0j, v0, C.red)
    vector(ax, 0j, v1, C.orange)
    vector(ax, v0, v1, C.blue)
    ax.text(44, 12, "before: 80 µm", color=C.red)
    ax.text(-19, 13, "with trial mass:\n50 µm", color=C.orange, ha="right")
    ax.text(22, 50, "effect of 10 g at 0°", color=C.blue)
    ax.set_title("What one trial mass did")
    vector(bx, 0j, v0, C.red, lw=8)
    vector(bx, v0, 0j, C.blue)
    ax_text = f"{abs(correction):.2f} g at {np.degrees(np.angle(correction)):.0f}°"
    bx.text(-20, 38, f"effect of {ax_text}", color=C.blue)
    bx.text(38, 12, "before", color=C.red)
    bx.set_title("Shrink and turn it to cancel the red arrow")
    for axis in (ax, bx):
        axis.axhline(0, color=C.gray, lw=0.8)
        axis.axvline(0, color=C.gray, lw=0.8)
        axis.set(xlim=(-65, 100), ylim=(-15, 75), aspect="equal", xlabel="[µm]")
    ax.set_ylabel("[µm]")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for zeta in DAMPING_RATIOS:
        s_peak, a_peak = peak_response(zeta)
        print(
            f"zeta = {zeta:4.2f}: peak |z|/e = {a_peak:6.3f} at s = {s_peak:.4f}; "
            f"|z|/e at s = 1: {1 / (2 * zeta):.3f}"
        )
    s_chk = np.array(CHECK_SPEEDS)
    results = [integrate_response(s, CHECK_ZETA) for s in s_chk]
    amp_chk = np.array([r[0] for r in results])
    lag_chk = np.array([r[1] for r in results])
    amp_ref, lag_ref = unbalance_response(s_chk, CHECK_ZETA)
    print(
        f"time integration (zeta = {CHECK_ZETA}): max amplitude error "
        f"{np.abs(amp_chk - amp_ref).max():.1e}, max phase error "
        f"{np.degrees(np.abs(lag_chk - lag_ref)).max():.1e} deg"
    )

    mass, i_polar, i_diam, stiffness = overhung_rotor()
    w0 = whirl_frequencies(0.0, mass, i_polar, i_diam, stiffness)
    print(
        f"overhung disk: m = {mass:.3f} kg, Ip = {i_polar:.5f}, Id = {i_diam:.5f} kg m^2; "
        f"non-rotating frequencies {w0[2] / (2 * np.pi):.1f} and {w0[3] / (2 * np.pi):.1f} Hz"
    )
    campbell = campbell_data()
    for label, direction in (("forward", +1), ("backward", -1)):
        speeds = critical_speeds(mass, i_polar, i_diam, stiffness, direction)
        print(
            f"{label} critical speeds: "
            + ", ".join(f"{w * 30 / np.pi:.0f} rpm" for w in speeds)
        )

    w_c = midspan_critical_speed()
    print(
        f"disk at mid-span: critical speed {w_c:.1f} rad/s = {w_c * 30 / np.pi:.0f} rpm"
    )
    for turns in (400, 40):
        s, amplitude = run_up(turns, MIDSPAN["zeta"])
        print(
            f"run-up in {turns} vibrations ({2 * np.pi * turns / w_c:.1f} s): largest "
            f"|z|/e = {amplitude.max():.1f} at s = {s[amplitude.argmax()]:.2f}"
        )
    alpha, correction = balance()
    print(
        f"balancing: alpha = {abs(alpha):.2f} um/g at {np.degrees(np.angle(alpha)):.1f} deg, "
        f"correction {abs(correction):.2f} g at {np.degrees(np.angle(correction)):.1f} deg"
    )

    finish_figures(
        {
            "rotor_jeffcott_campbell.png": make_figure((s_chk, amp_chk, lag_chk)),
            "campbell_diagram.png": plot_campbell(campbell),
            "heavy_spot.png": plot_orbits(),
            "run_up.png": plot_run_up(),
            "balancing_vectors.png": plot_balancing(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
