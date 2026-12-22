"""Double pendulum from Lagrange's equations: energy check, normal modes and chaos.

The two Lagrange equations of a planar double pendulum (point masses on
massless rods) are solved for the angular accelerations and integrated with the
adaptive Runge-Kutta 4(5) method of scipy. Linearizing about the hanging
equilibrium gives M q'' + K q = 0; the eigenfrequencies of K phi = w^2 M phi
are compared with the frequencies of the nonlinear motion started at small
amplitude in each mode shape. A large-amplitude release shows chaotic motion
and the relative drift of the total energy T + V, which measures the
integration error because the exact system conserves it, and two releases that
differ by a millionth of a radian show how fast the memory of the start is lost.

Two smaller systems accompany it: a bead on a spinning hoop, whose rest
position at the bottom becomes unstable at a critical speed, and a simple
pendulum integrated with three schemes to compare their energy errors.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # g (m/s^2)
M1, M2 = 1.0, 1.0  # bob masses (kg)
L1, L2 = 1.0, 1.0  # rod lengths (m)
SMALL_AMPLITUDE = 0.02  # largest angle of the small-amplitude runs (rad)
SMALL_DURATION = 40.0  # duration of the small-amplitude runs (s)
LARGE_START = (np.radians(120.0), np.radians(-10.0), 0.0, 0.0)  # th1, th2, w1, w2
LARGE_DURATION = 20.0  # duration of the chaotic run (s)
RTOL, ATOL = 1e-10, 1e-12  # RK45 tolerances
SAMPLES_PER_SECOND = 200  # output sampling of the integrated trajectories
NUDGE = 1e-6  # change of the first angle in the second large release (rad)
HOOP_RADIUS = 0.2  # (m)
STEP = 0.05  # time step of the scheme comparison (s)
STEP_DURATION = 60.0  # (s)


def accelerations(theta1, theta2, omega1, omega2, m1=M1, m2=M2, l1=L1, l2=L2):
    """Solve the two Lagrange equations for the angular accelerations.

    (m1 + m2) l1 th1'' + m2 l2 cos(d) th2'' = -m2 l2 sin(d) w2^2 - (m1 + m2) g sin th1
    l1 cos(d) th1'' + l2 th2'' = l1 sin(d) w1^2 - g sin th2,  with d = th1 - th2
    """
    d = theta1 - theta2
    a11 = (m1 + m2) * l1
    a12 = m2 * l2 * np.cos(d)
    a21 = l1 * np.cos(d)
    a22 = l2
    b1 = -m2 * l2 * np.sin(d) * omega2**2 - (m1 + m2) * GRAVITY * np.sin(theta1)
    b2 = l1 * np.sin(d) * omega1**2 - GRAVITY * np.sin(theta2)
    det = a11 * a22 - a12 * a21
    return (b1 * a22 - a12 * b2) / det, (a11 * b2 - a21 * b1) / det


def rhs(_t, state):
    """First-order system for the state (th1, th2, w1, w2)."""
    theta1, theta2, omega1, omega2 = state
    alpha1, alpha2 = accelerations(theta1, theta2, omega1, omega2)
    return [omega1, omega2, alpha1, alpha2]


def energy(state, m1=M1, m2=M2, l1=L1, l2=L2):
    """Total energy T + V (J) with V = 0 at the pivot height."""
    theta1, theta2, omega1, omega2 = state
    kinetic = 0.5 * (m1 + m2) * l1**2 * omega1**2 + 0.5 * m2 * l2**2 * omega2**2
    kinetic += m2 * l1 * l2 * omega1 * omega2 * np.cos(theta1 - theta2)
    potential = -(m1 + m2) * GRAVITY * l1 * np.cos(theta1)
    potential -= m2 * GRAVITY * l2 * np.cos(theta2)
    return kinetic + potential


def energy_drift(states):
    """Energy error relative to the energy above the hanging rest state."""
    e = energy(states)
    return (e - e[0]) / (e[0] - energy([0.0, 0.0, 0.0, 0.0]))


def linearized_matrices(m1=M1, m2=M2, l1=L1, l2=L2):
    """Mass and stiffness matrices of the motion about theta1 = theta2 = 0."""
    mass = np.array([[(m1 + m2) * l1**2, m2 * l1 * l2], [m2 * l1 * l2, m2 * l2**2]])
    stiffness = np.diag([(m1 + m2) * GRAVITY * l1, m2 * GRAVITY * l2])
    return mass, stiffness


def linear_modes():
    """Eigenfrequencies (rad/s) and mode shapes (columns, largest entry 1)."""
    mass, stiffness = linearized_matrices()
    omega_sq, modes = eigh(stiffness, mass)
    modes = modes / modes[np.argmax(np.abs(modes), axis=0), [0, 1]]
    return np.sqrt(omega_sq), modes


def integrate(state0, duration):
    """Integrate with RK45; return sample times and states (4, n)."""
    t_eval = np.linspace(0.0, duration, int(duration * SAMPLES_PER_SECOND) + 1)
    sol = solve_ivp(
        rhs, (0.0, duration), state0, method="RK45", t_eval=t_eval, rtol=RTOL, atol=ATOL
    )
    return sol.t, sol.y


def measured_frequency(t, signal):
    """Angular frequency from the mean spacing of upward zero crossings."""
    s0, s1 = signal[:-1], signal[1:]
    idx = np.nonzero((s0 < 0.0) & (s1 >= 0.0))[0]
    crossings = t[idx] - s0[idx] * (t[idx + 1] - t[idx]) / (s1[idx] - s0[idx])
    return 2.0 * np.pi / np.mean(np.diff(crossings))


def small_amplitude_study():
    """Start in each linear mode shape and measure the nonlinear frequency."""
    omegas, modes = linear_modes()
    measured = []
    runs = []
    for j in range(2):
        q0 = SMALL_AMPLITUDE * modes[:, j]
        t, y = integrate([q0[0], q0[1], 0.0, 0.0], SMALL_DURATION)
        measured.append(measured_frequency(t, y[0]))
        runs.append((t, y))
    return omegas, modes, np.array(measured), runs


def nudged_release():
    """The large release with its first angle changed by NUDGE."""
    start = (LARGE_START[0] + NUDGE, *LARGE_START[1:])
    return integrate(start, LARGE_DURATION)


def hoop_equilibrium(omega, radius=HOOP_RADIUS):
    """Stable rest angle (rad) of a bead on a hoop spinning at omega about its diameter."""
    omega = np.asarray(omega, dtype=float)
    ratio = np.divide(
        GRAVITY / radius, omega**2, out=np.full_like(omega, np.inf), where=omega > 0.0
    )
    return np.arccos(np.minimum(ratio, 1.0))


def hoop_potential(theta, omega, radius=HOOP_RADIUS):
    """Effective potential of the bead per unit m g R."""
    return -np.cos(theta) - 0.5 * radius * omega**2 / GRAVITY * np.sin(theta) ** 2


def hoop_frequency(omega, radius=HOOP_RADIUS):
    """Frequency (rad/s) of small oscillations about the stable rest angle."""
    angle = hoop_equilibrium(omega, radius)
    curvature = GRAVITY / radius * np.cos(angle) - omega**2 * np.cos(2.0 * angle)
    return np.sqrt(np.maximum(curvature, 0.0))


def _pendulum_pull(theta):
    return -GRAVITY / L1 * np.sin(theta)


def _euler_step(theta, omega, h):
    return theta + h * omega, omega + h * _pendulum_pull(theta)


def _leapfrog_step(theta, omega, h):
    half = omega + 0.5 * h * _pendulum_pull(theta)
    theta = theta + h * half
    return theta, half + 0.5 * h * _pendulum_pull(theta)


def _rk4_step(theta, omega, h):
    def slope(state):
        return np.array([state[1], _pendulum_pull(state[0])])

    y = np.array([theta, omega])
    k1 = slope(y)
    k2 = slope(y + 0.5 * h * k1)
    k3 = slope(y + 0.5 * h * k2)
    k4 = slope(y + h * k3)
    return y + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


SCHEMES = {"Euler": _euler_step, "leapfrog": _leapfrog_step, "Runge-Kutta 4": _rk4_step}


def scheme_energy_error(name, h=STEP, duration=STEP_DURATION, start=np.pi / 2.0):
    """Relative energy error of a simple pendulum released from rest at `start`.

    The energy is measured from the hanging position. Returns times and errors.
    """
    steps = round(duration / h)
    state = (start, 0.0)
    energy_history = np.empty(steps + 1)
    for i in range(steps + 1):
        theta, omega = state
        energy_history[i] = 0.5 * L1 * omega**2 + GRAVITY * (1.0 - np.cos(theta))
        state = SCHEMES[name](theta, omega, h)
    return h * np.arange(steps + 1), energy_history / energy_history[0] - 1.0


def make_figure(omegas, runs):
    """Draw the two modes as shapes and in time, and the spectrum of a mixed start."""
    fig, axes = plt.subplots(
        1, 3, figsize=(14.0, 4.6), gridspec_kw={"width_ratios": [0.75, 1.2, 1.1]}
    )
    ax_shape, ax_time, ax_spec = axes
    colors = (C.blue, C.orange)
    for j, ((t, y), color) in enumerate(zip(runs, colors)):
        # Shapes are drawn with angles enlarged to be visible.
        a1, a2 = 14.0 * y[0, 0], 14.0 * y[1, 0]
        x = 1.6 * j + np.array([0.0, np.sin(a1), np.sin(a1) + np.sin(a2)])
        z = -np.array([0.0, np.cos(a1), np.cos(a1) + np.cos(a2)])
        ax_shape.plot([1.6 * j] * 2, [0.0, -2.0], ":", color=C.gray, lw=1.2)
        ax_shape.plot(x, z, "-o", color=color, ms=11, markevery=[1, 2])
        ax_shape.plot(1.6 * j, 0.0, "s", color=C.gray, ms=7)
        ax_shape.text(
            1.6 * j,
            -2.45,
            f"{omegas[j] / (2 * np.pi):.2f} Hz",
            color=color,
            ha="center",
        )
        window = t <= 6.0
        ax_time.plot(t[window], np.degrees(y[0][window]), color=color)
        ax_time.plot(t[window], np.degrees(y[1][window]), "--", color=color, lw=1.4)
    ax_shape.set(xlim=(-0.6, 2.4), ylim=(-2.6, 0.2), aspect="equal")
    ax_shape.set_title("The two modes (enlarged)")
    ax_shape.axis("off")
    ax_time.plot([], [], color=C.gray, label="upper rod")
    ax_time.plot([], [], "--", color=C.gray, lw=1.4, label="lower rod")
    ax_time.set(
        xlabel="time (s)",
        ylabel="angle (degrees)",
        title="Released in a mode, it stays in it",
        xlim=(0.0, 6.0),
        ylim=(-1.3, 1.75),
    )
    ax_time.legend(fontsize=11, loc="upper center", ncol=2)

    # A start with only the upper rod displaced excites both modes.
    t_mix, y_mix = integrate([SMALL_AMPLITUDE, 0.0, 0.0, 0.0], SMALL_DURATION)
    freq = np.fft.rfftfreq(len(t_mix), t_mix[1] - t_mix[0])
    spectrum = np.abs(np.fft.rfft(y_mix[0] * np.hanning(len(t_mix))))
    ax_spec.plot(freq, spectrum / spectrum.max(), color=C.ink)
    for w, color in zip(omegas, colors):
        ax_spec.axvline(w / (2 * np.pi), color=color, linestyle="--", lw=1.5)
    ax_spec.set(
        xlim=(0.0, 1.4),
        ylim=(0.0, 1.1),
        xlabel="frequency (Hz)",
        ylabel="amplitude (largest = 1)",
        title="Any other start mixes the two",
    )
    fig.tight_layout()
    return fig


def plot_chaos(t, y):
    """Path of the lower bob, and the distance between two almost equal releases."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.9), gridspec_kw={"width_ratios": [1.0, 1.35]}
    )
    x1, z1 = L1 * np.sin(y[0]), -L1 * np.cos(y[0])
    x2, z2 = x1 + L2 * np.sin(y[1]), z1 - L2 * np.cos(y[1])
    left.plot(x2, z2, color=C.blue, lw=0.9)
    left.plot([0, x1[0], x2[0]], [0, z1[0], z2[0]], "-o", color=C.ink, ms=8)
    left.set(
        xlim=(-2.15, 2.15),
        ylim=(-2.15, 2.15),
        aspect="equal",
        xlabel="$x$ (m)",
        ylabel="$z$ (m)",
        title=f"The lower bob for {LARGE_DURATION:.0f} s",
    )
    apart = np.abs(nudged_release()[1][0] - y[0])
    right.semilogy(t, np.maximum(apart, 1e-9), color=C.red, lw=1.2)
    right.axhline(NUDGE, color=C.gray, ls="--", lw=1)
    right.text(19.8, 0.35 * NUDGE, "difference at the start", color=C.gray, ha="right")
    right.set(
        xlabel="time (s)",
        ylabel="difference of the upper angle (rad)",
        title="A millionth of a radian grows a millionfold",
        xlim=(0.0, LARGE_DURATION),
        ylim=(1e-7, 1e2),
    )
    right.minorticks_off()
    fig.tight_layout()
    return fig


def plot_hoop():
    """Effective potential and rest angle of the bead on the spinning hoop."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.6))
    critical = np.sqrt(GRAVITY / HOOP_RADIUS)
    theta = np.radians(np.linspace(-110.0, 110.0, 441))
    for omega, color in ((4.0, C.blue), (critical, C.gray), (10.0, C.orange)):
        left.plot(
            np.degrees(theta),
            hoop_potential(theta, omega),
            color=color,
            label=f"{omega:.0f} rad/s",
        )
        for sign in (-1.0, 1.0):
            rest = sign * hoop_equilibrium(omega)
            left.plot(
                np.degrees(rest), hoop_potential(rest, omega), "o", color=color, ms=8
            )
    left.set(
        xlabel="angle from the bottom (degrees)",
        ylabel="effective potential / $mgR$",
        title="The valley splits in two",
        xlim=(-110.0, 110.0),
        ylim=(-1.4, 0.6),
    )
    left.legend(loc="upper center", ncol=3, fontsize=11)
    speed = np.linspace(0.0, 20.0, 801)
    angle = np.degrees(hoop_equilibrium(speed))
    right.plot(speed, angle, color=C.blue, label="stable")
    right.plot(speed, -angle, color=C.blue)
    fast = speed[speed >= critical]
    right.plot(fast, np.zeros_like(fast), "--", color=C.red, label="unstable")
    right.set(
        xlabel="speed of the hoop (rad/s)",
        ylabel="rest angle (degrees)",
        title=f"The bottom gives way at {critical:.0f} rad/s",
        xlim=(0.0, 20.0),
        ylim=(-95.0, 95.0),
        yticks=np.arange(-90, 91, 45),
    )
    right.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_schemes():
    """Energy error of three schemes with the same time step."""
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    colors = (C.red, C.blue, C.orange)
    spots = ((40.0, 0.8), (40.0, 2e-2), (40.0, 8e-6))
    for name, color, spot in zip(SCHEMES, colors, spots):
        t, error = scheme_energy_error(name)
        ax.semilogy(t[1:], np.maximum(np.abs(error[1:]), 1e-9), color=color, lw=1.2)
        ax.text(
            *spot,
            name.replace("-", "\u2013"),
            color=color,
            ha="center",
            bbox={"fc": "white", "ec": "none", "pad": 1.5},
        )
    ax.set(
        xlabel="time (s)",
        ylabel="energy error / energy",
        title="Euler gains, Runge\u2013Kutta drifts, leapfrog stays",
        xlim=(0.0, STEP_DURATION),
        ylim=(1e-8, 1e2),
    )
    ax.minorticks_off()
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    omegas, modes, measured, runs = small_amplitude_study()
    for j in range(2):
        print(
            f"mode {j + 1}: linearized omega = {omegas[j]:.5f} rad/s, "
            f"nonlinear at {SMALL_AMPLITUDE} rad = {measured[j]:.5f} rad/s, "
            f"shape theta2/theta1 = {modes[1, j] / modes[0, j]:+.4f}"
        )
    exact = (
        np.sqrt(GRAVITY / L1 * (2.0 - np.sqrt(2.0))),
        np.sqrt(GRAVITY / L1 * (2.0 + np.sqrt(2.0))),
    )
    print(f"closed form (equal m, l): {exact[0]:.5f}, {exact[1]:.5f} rad/s")
    t_large, y_large = integrate(LARGE_START, LARGE_DURATION)
    drift = np.max(np.abs(energy_drift(y_large)))
    print(f"large run: max |E - E0| / (E0 - E_rest) = {drift:.2e}")
    apart = np.abs(nudged_release()[1][0] - y_large[0])
    for level in (1e-3, 1.0):
        print(
            f"releases {NUDGE:g} rad apart differ by {level:g} rad after "
            f"{t_large[np.argmax(apart > level)]:.1f} s"
        )
    print(
        f"hoop: critical speed {np.sqrt(GRAVITY / HOOP_RADIUS):.2f} rad/s, "
        f"rest angle at 10 rad/s = {np.degrees(hoop_equilibrium(10.0)):.1f} deg"
    )
    for name in SCHEMES:
        error = scheme_energy_error(name)[1]
        print(
            f"{name}: energy error {error[-1]:+.2e} at the end, largest {np.abs(error).max():.2e}"
        )

    finish_figures(
        {
            "dynamics_double_pendulum_lagrange.png": make_figure(omegas, runs),
            "chaos.png": plot_chaos(t_large, y_large),
            "hoop.png": plot_hoop(),
            "integrator_energy.png": plot_schemes(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
