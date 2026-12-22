"""Single-degree-of-freedom vibration: free decay, frequency response and transmissibility.

A mass-spring-damper with natural frequency 1 Hz is released from a 10 mm
displacement for damping ratios 0 (undamped), 0.1 (underdamped), 1 (critical)
and 2 (overdamped). The closed-form free response is compared with the
Newmark-beta average-acceleration integrator. The steady-state magnification
factor and phase lag of harmonic forcing and the displacement transmissibility
of base excitation are plotted for several damping ratios, with the resonance
peaks at r = sqrt(1 - 2 zeta^2) marked. A coarse Newmark run shows what a large
time step does: the amplitude stays right and the period does not.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

MASS = 1.0  # m (kg)
NATURAL_FREQUENCY_HZ = 1.0  # f_n (Hz)
STIFFNESS = MASS * (2.0 * np.pi * NATURAL_FREQUENCY_HZ) ** 2  # k (N/m)
X0 = 0.010  # initial displacement (m)
V0 = 0.0  # initial velocity (m/s)
DURATION = 3.0  # length of the free-decay record (s)
STEPS_PER_PERIOD = 50  # Newmark time step dt = T_n / 50
FREE_ZETAS = (0.0, 0.1, 1.0, 2.0)  # damping ratios of the free-decay panel
FRF_ZETAS = (0.05, 0.1, 0.25, 1.0 / np.sqrt(2.0))  # damping ratios of FRFs
NEWMARK_BETA = 0.25  # average acceleration (unconditionally stable, no damping)
NEWMARK_GAMMA = 0.5


def damping_coefficient(zeta, m=MASS, k=STIFFNESS):
    """Viscous damping c (N s/m) giving damping ratio zeta."""
    return 2.0 * zeta * np.sqrt(k * m)


def free_response(t, zeta, omega_n, x0=X0, v0=V0):
    """Closed-form free response x(t) of m x'' + c x' + k x = 0 for any zeta >= 0."""
    t = np.asarray(t, dtype=float)
    if zeta < 1.0:
        wd = omega_n * np.sqrt(1.0 - zeta**2)
        return np.exp(-zeta * omega_n * t) * (
            x0 * np.cos(wd * t) + (v0 + zeta * omega_n * x0) / wd * np.sin(wd * t)
        )
    if zeta == 1.0:
        return np.exp(-omega_n * t) * (x0 + (v0 + omega_n * x0) * t)
    root = np.sqrt(zeta**2 - 1.0)
    s1 = (-zeta + root) * omega_n
    s2 = (-zeta - root) * omega_n
    c1 = (v0 - s2 * x0) / (s1 - s2)
    c2 = (s1 * x0 - v0) / (s1 - s2)
    return c1 * np.exp(s1 * t) + c2 * np.exp(s2 * t)


def newmark(m, c, k, force, dt, x0, v0, beta=NEWMARK_BETA, gamma=NEWMARK_GAMMA):
    """Integrate m x'' + c x' + k x = f(t) with the Newmark-beta method.

    `force` holds f at the n + 1 time levels. Returns displacement, velocity and
    acceleration arrays of the same length (incremental form, Chopra 2017).
    """
    n = len(force)
    x, v, a = np.zeros(n), np.zeros(n), np.zeros(n)
    x[0], v[0] = x0, v0
    a[0] = (force[0] - c * v0 - k * x0) / m
    k_hat = k + gamma / (beta * dt) * c + m / (beta * dt**2)
    coef_v = m / (beta * dt) + gamma / beta * c
    coef_a = m / (2.0 * beta) + dt * (gamma / (2.0 * beta) - 1.0) * c
    for i in range(n - 1):
        dp = force[i + 1] - force[i] + coef_v * v[i] + coef_a * a[i]
        dx = dp / k_hat
        dv = (
            gamma / (beta * dt) * dx
            - gamma / beta * v[i]
            + dt * (1.0 - gamma / (2.0 * beta)) * a[i]
        )
        da = dx / (beta * dt**2) - v[i] / (beta * dt) - a[i] / (2.0 * beta)
        x[i + 1], v[i + 1], a[i + 1] = x[i] + dx, v[i] + dv, a[i] + da
    return x, v, a


def magnification(r, zeta):
    """Dynamic magnification X k / F0 of harmonic forcing at frequency ratio r."""
    return 1.0 / np.sqrt((1.0 - r**2) ** 2 + (2.0 * zeta * r) ** 2)


def phase_lag(r, zeta):
    """Phase lag (rad, 0 to pi) of the displacement behind the force."""
    return np.arctan2(2.0 * zeta * r, 1.0 - r**2)


def transmissibility(r, zeta):
    """Displacement (base excitation) or force transmissibility."""
    return np.sqrt(1.0 + (2.0 * zeta * r) ** 2) * magnification(r, zeta)


def peak_frequency_ratio(zeta):
    """Frequency ratio of the magnification peak; nan when there is no peak."""
    return np.sqrt(1.0 - 2.0 * zeta**2) if zeta < 1.0 / np.sqrt(2.0) else np.nan


def free_decay_study():
    """Return time, analytic and Newmark responses for every zeta in FREE_ZETAS."""
    omega_n = np.sqrt(STIFFNESS / MASS)
    dt = 2.0 * np.pi / omega_n / STEPS_PER_PERIOD
    t = np.arange(0.0, DURATION + 0.5 * dt, dt)
    results = {}
    for zeta in FREE_ZETAS:
        c = damping_coefficient(zeta)
        x_num, _, _ = newmark(MASS, c, STIFFNESS, np.zeros_like(t), dt, X0, V0)
        results[zeta] = (free_response(t, zeta, omega_n), x_num)
    return t, results


def coarse_step_study(steps=(10, 20, 50), periods=5):
    """Undamped Newmark runs with few steps per period: {steps: (t, x)} in units of x0."""
    omega_n = np.sqrt(STIFFNESS / MASS)
    period = 2.0 * np.pi / omega_n
    runs = {}
    for n in steps:
        t = np.arange(periods * n + 1) * period / n
        x, _, _ = newmark(MASS, 0.0, STIFFNESS, np.zeros_like(t), period / n, 1.0, 0.0)
        runs[n] = (t, x)
    return runs


def newmark_period_ratio(steps):
    """Period of the average-acceleration method over the exact one, undamped.

    One step turns the solution by the angle 2 atan(omega dt / 2) in the phase plane.
    """
    h = 2.0 * np.pi / steps
    return h / (2.0 * np.arctan(0.5 * h))


def make_figure():
    """Draw magnification, phase and transmissibility."""
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.7))
    r = np.linspace(0.0, 3.0, 1201)
    for zeta, color in zip(FRF_ZETAS, (C.red, C.orange, C.blue, C.aqua)):
        label = rf"$\zeta$ = {zeta:.2g}"
        axes[0].plot(r, magnification(r, zeta), color=color, label=label)
        axes[1].plot(r, np.degrees(phase_lag(r, zeta)), color=color, label=label)
        axes[2].plot(r, transmissibility(r, zeta), color=color, label=label)
        rp = peak_frequency_ratio(zeta)
        if np.isfinite(rp):
            axes[0].plot(rp, magnification(rp, zeta), "o", color=color, ms=6)
    ticks = {
        "yticks": [0.1, 0.3, 1, 3, 10],
        "yticklabels": ["0.1", "0.3", "1", "3", "10"],
    }
    axes[0].set(
        yscale="log",
        ylim=(0.08, 20.0),
        ylabel="amplitude / static deflection",
        title="The answer to a shaking force",
        **ticks,
    )
    axes[1].set(
        ylim=(0.0, 180.0),
        yticks=np.arange(0, 181, 45),
        ylabel="lag behind the force (degrees)",
        title="From in step to opposite",
    )
    axes[2].axvline(np.sqrt(2.0), color=C.gray, linestyle="--", linewidth=1.0)
    axes[2].axhline(1.0, color=C.gray, linewidth=0.8)
    axes[2].text(1.47, 0.1, "isolation begins", color=C.gray, fontsize=11)
    axes[2].set(
        yscale="log",
        ylim=(0.08, 20.0),
        ylabel="transmitted / applied",
        title="What passes through the mounts",
        **ticks,
    )
    for ax in axes:
        ax.set(xlim=(0.0, 3.0), xlabel=r"forcing / natural frequency, $r$")
        ax.minorticks_off()
    axes[0].legend(fontsize=11, loc="upper right")
    fig.tight_layout()
    return fig


def plot_free_decay(t, results):
    """The damping regimes, and the constant ratio of successive peaks."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    labels = {0.0: "none", 0.1: "underdamped", 1.0: "critical", 2.0: "overdamped"}
    colors = (C.light, C.blue, C.aqua, C.orange)
    for (zeta, (x_exact, x_num)), color in zip(results.items(), colors):
        label = rf"$\zeta$ = {zeta:g}, {labels[zeta]}"
        left.plot(t, 1e3 * x_exact, color=color, label=label)
        if zeta > 0.0:
            left.plot(t[::5], 1e3 * x_num[::5], "o", color=color, ms=4)
    left.axhline(0.0, color=C.gray, linewidth=0.8)
    left.set(
        xlabel="time (s)",
        ylabel="displacement (mm)",
        title="Critical damping comes home first",
        xlim=(0.0, DURATION),
        ylim=(-11.0, 18.0),
    )
    left.legend(fontsize=10, loc="upper center", ncol=2)

    zeta, omega_n = 0.05, np.sqrt(STIFFNESS / MASS)
    time = np.linspace(0.0, 6.0, 1500)
    x = 1e3 * free_response(time, zeta, omega_n)
    decay = 1e3 * X0 * np.exp(-zeta * omega_n * time)
    period = 2.0 * np.pi / (omega_n * np.sqrt(1.0 - zeta**2))
    peaks = period * np.arange(6)
    height = 1e3 * free_response(peaks, zeta, omega_n)
    right.plot(time, x, color=C.blue)
    for sign in (1.0, -1.0):
        right.plot(time, sign * decay, ":", color=C.gray, lw=1.5)
    right.plot(peaks, height, "o", color=C.red, ms=7)
    for tp, hp in zip(peaks, height):
        right.text(tp + 0.12, hp + 0.3, f"{hp:.1f}", color=C.red, fontsize=11)
    right.set(
        xlabel="time (s)",
        ylabel="displacement (mm)",
        title=rf"Each peak is {height[1] / height[0]:.0%} of the one before",
        xlim=(0.0, 6.0),
        ylim=(-11.0, 12.0),
    )
    fig.tight_layout()
    return fig


def plot_time_step():
    """Undamped oscillation with too large a time step."""
    fig, ax = plt.subplots(figsize=(9.5, 4.4))
    runs = coarse_step_study((10, 20))
    t = np.linspace(0.0, runs[10][0][-1], 1000)
    ax.plot(t, np.cos(np.sqrt(STIFFNESS / MASS) * t), color=C.blue, label="exact")
    for n, color, marker in ((20, C.aqua, "s"), (10, C.red, "o")):
        ax.plot(*runs[n], "-" + marker, color=color, ms=5, lw=1.2, label=f"{n} steps")
    ax.set(
        xlabel="time in natural periods",
        ylabel=r"displacement / $x_0$",
        title="Newmark's method keeps the height and loses the time",
        xlim=(0.0, t[-1]),
        ylim=(-1.15, 1.6),
    )
    ax.legend(loc="upper center", ncol=3, title="steps per period", fontsize=11)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    t, results = free_decay_study()
    print(f"k = {STIFFNESS:.2f} N/m, omega_n = {np.sqrt(STIFFNESS / MASS):.4f} rad/s")
    for zeta, (x_exact, x_num) in results.items():
        error = np.max(np.abs(x_num - x_exact)) / X0
        print(f"zeta = {zeta:3g}: max |Newmark - exact| / x0 = {error:.2e}")
    for zeta in FRF_ZETAS:
        rp = peak_frequency_ratio(zeta)
        if np.isfinite(rp):
            print(
                f"zeta = {zeta:.3f}: peak at r = {rp:.4f}, "
                f"M_max = {magnification(rp, zeta):.3f}, 1/(2 zeta) = {0.5 / zeta:.3f}"
            )
        else:
            print(f"zeta = {zeta:.3f}: no resonance peak, M decreases from 1")

    finish_figures(
        {
            "dynamics_sdof_response.png": make_figure(),
            "free_decay.png": plot_free_decay(t, results),
            "time_step.png": plot_time_step(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
