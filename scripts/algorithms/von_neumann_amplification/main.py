"""Von Neumann amplification factors of classic advection and diffusion schemes.

Evaluates the amplification factor G(theta) of FTCS, first-order upwind,
Lax-Friedrichs and Lax-Wendroff for u_t + a u_x = 0 and of FTCS, BTCS and
Crank-Nicolson for u_t = nu u_xx, where theta = k dx is the phase angle of a
Fourier mode per cell. It then marches a square wave on a periodic grid with
each scheme, so the damping, dispersion and growth that |G| and arg(G) predict
can be seen in the solution, and lets an unstable scheme amplify round-off error.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

COURANT = 0.8  # C = a dt / dx for the advection panels
UNSTABLE_COURANT = 1.1  # upwind above the CFL limit
N_CELLS = 100  # periodic grid on [0, 1)
PULSE = (0.2, 0.4)  # square wave u = 1 on this interval, 0 elsewhere
GROWTH_STEPS = 60  # steps in the growth panel
DIFFUSION_NUMBERS = (0.25, 0.5, 0.6)  # r = nu dt / dx^2 for FTCS in the G panel
IMPLICIT_R = 5.0  # r for BTCS and Crank-Nicolson
DIFFUSION_TIME = 1.0e-3  # nu t for the diffusion march (m^2 with nu in m^2/s, t in s)
ROUND_OFF_R = (0.45, 0.55)  # just below and just above the limit of FTCS diffusion
ROUND_OFF_STEPS = 205  # long enough for round-off to reach the size of the solution

ADVECTION_SCHEMES = ("FTCS", "Upwind", "Lax-Friedrichs", "Lax-Wendroff")
COLORS = dict(zip(ADVECTION_SCHEMES, (C.red, C.orange, C.aqua, C.blue)))


def advection_amplification(scheme, theta, c):
    """G(theta) of a two-level scheme for u_t + a u_x = 0 with a > 0 and Courant number c."""
    if scheme == "FTCS":
        return 1.0 - 1j * c * np.sin(theta)
    if scheme == "Upwind":
        return 1.0 - c * (1.0 - np.exp(-1j * theta))
    if scheme == "Lax-Friedrichs":
        return np.cos(theta) - 1j * c * np.sin(theta)
    if scheme == "Lax-Wendroff":
        return 1.0 - 1j * c * np.sin(theta) - c**2 * (1.0 - np.cos(theta))
    raise ValueError(scheme)


def diffusion_amplification(scheme, theta, r):
    """G(theta) for u_t = nu u_xx with r = nu dt / dx^2 (real for all three schemes)."""
    s = np.sin(0.5 * theta) ** 2
    if scheme == "FTCS":
        return 1.0 - 4.0 * r * s
    if scheme == "BTCS":
        return 1.0 / (1.0 + 4.0 * r * s)
    if scheme == "Crank-Nicolson":
        return (1.0 - 2.0 * r * s) / (1.0 + 2.0 * r * s)
    raise ValueError(scheme)


def relative_phase_speed(scheme, theta, c):
    """Numerical over exact phase change per step, -arg(G) / (c theta); 1 is exact."""
    return -np.angle(advection_amplification(scheme, theta, c)) / (c * theta)


def advection_step(u, scheme, c):
    """One step of the named scheme on a periodic grid (a > 0)."""
    up, um = np.roll(u, -1), np.roll(u, 1)  # u_{i+1}, u_{i-1}
    if scheme == "FTCS":
        return u - 0.5 * c * (up - um)
    if scheme == "Upwind":
        return u - c * (u - um)
    if scheme == "Lax-Friedrichs":
        return 0.5 * (up + um) - 0.5 * c * (up - um)
    if scheme == "Lax-Wendroff":
        return u - 0.5 * c * (up - um) + 0.5 * c**2 * (up - 2.0 * u + um)
    raise ValueError(scheme)


def periodic_second_difference(n):
    """Dense periodic matrix of u_{i+1} - 2 u_i + u_{i-1}."""
    d = -2.0 * np.eye(n) + np.eye(n, k=1) + np.eye(n, k=-1)
    d[0, -1] = d[-1, 0] = 1.0
    return d


def diffusion_march(u0, scheme, r, steps):
    """March u_t = nu u_xx on a periodic grid with FTCS, BTCS or Crank-Nicolson."""
    n = len(u0)
    d2 = periodic_second_difference(n)
    eye = np.eye(n)
    if scheme == "FTCS":
        step = eye + r * d2
    elif scheme == "BTCS":
        step = np.linalg.inv(eye - r * d2)
    elif scheme == "Crank-Nicolson":
        step = np.linalg.solve(eye - 0.5 * r * d2, eye + 0.5 * r * d2)
    else:
        raise ValueError(scheme)
    u = u0.copy()
    for _ in range(steps):
        u = step @ u
    return u


def square_wave(x, pulse=PULSE):
    """1 inside the pulse interval, 0 outside."""
    return ((x >= pulse[0]) & (x < pulse[1])).astype(float)


def exact_diffusion(u0, nu_t):
    """Exact periodic heat-equation solution of the trigonometric interpolant of u0."""
    n = len(u0)
    k = 2.0 * np.pi * np.fft.fftfreq(n, d=1.0 / n)  # wavenumbers on [0, 1)
    return np.real(np.fft.ifft(np.fft.fft(u0) * np.exp(-(k**2) * nu_t)))


def numerical_viscosity_upwind(a, dx, c):
    """Leading-order artificial viscosity of first-order upwind: a dx (1 - c) / 2."""
    return 0.5 * a * dx * (1.0 - c)


def cell_centres():
    """Centres of the N_CELLS periodic cells on [0, 1)."""
    return (np.arange(N_CELLS) + 0.5) / N_CELLS


def round_off_growth(r, steps=ROUND_OFF_STEPS):
    """FTCS diffusion of one smooth sine wave, whose exact discrete solution is known.

    Returns the final values and, for every step, the largest deviation from
    G^n sin(2 pi x). In exact arithmetic the deviation would be zero.
    """
    wave = np.sin(2 * np.pi * cell_centres())
    g = diffusion_amplification("FTCS", 2 * np.pi / N_CELLS, r)
    u, deviation = wave.copy(), []
    for n in range(1, steps + 1):
        u = u + r * (np.roll(u, -1) - 2 * u + np.roll(u, 1))
        deviation.append(np.max(np.abs(u - g**n * wave)))
    return u, np.array(deviation)


def plot_round_off():
    """A smooth solution destroyed by its own rounding errors."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    x = cell_centres()
    for r, color in zip(ROUND_OFF_R, (C.blue, C.red)):
        u, deviation = round_off_growth(r)
        n = np.arange(1, len(deviation) + 1)
        left.plot(x, u, color=color, lw=1.6, label=f"r = {r}")
        right.semilogy(n, np.maximum(deviation, 1e-17), color=color, label=f"r = {r}")
    growth = abs(diffusion_amplification("FTCS", np.pi, ROUND_OFF_R[1]))
    n = np.array([60, 200])
    right.semilogy(n, 1e-14 * growth ** (n - 60.0), ":", color=C.gray, lw=1.5)
    right.text(135, 1e-11, f"slope {growth:.1f} per step", color=C.gray)
    left.set(
        xlabel="x [m]",
        ylabel="u",
        title=f"The same sine wave after {len(deviation)} steps",
    )
    right.set(
        xlabel="time step n",
        ylabel="deviation from the exact discrete wave",
        title="Round-off is the seed",
        ylim=(1e-17, 1e4),
    )
    left.legend(loc="lower left")
    right.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_amplification():
    """Amplitude and speed of every wave the grid can carry."""
    theta = np.linspace(1e-3, np.pi, 400)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8), sharex=True)
    for scheme in ADVECTION_SCHEMES:
        g = np.abs(advection_amplification(scheme, theta, COURANT))
        left.plot(theta, g, color=COLORS[scheme], label=scheme)
        speed = relative_phase_speed(scheme, theta, COURANT)
        right.plot(theta, speed, color=COLORS[scheme])
    for ax in (left, right):
        ax.axhline(1, color=C.gray, lw=1)
        ax.set_xticks(
            (0, np.pi / 4, np.pi / 2, np.pi), ("0", r"$\pi/4$", r"$\pi/2$", r"$\pi$")
        )
        ax.set_xlabel(r"phase angle per cell $\theta = k\Delta x$")
    left.set(ylabel="|G|", title="Amplitude per step: above 1 is fatal", ylim=(0, 1.75))
    right.set(
        ylabel="numerical / exact speed",
        title="Speed: only long waves keep pace",
        ylim=(0, 1.35),
    )
    left.legend(fontsize=10, loc="upper left", ncol=2)
    fig.tight_layout()
    return fig


def march_advection(u0, scheme, c, steps):
    """Return the solution after ``steps`` and the largest |u| at every step."""
    u, largest = u0.copy(), [np.max(np.abs(u0))]
    for _ in range(steps):
        u = advection_step(u, scheme, c)
        largest.append(np.max(np.abs(u)))
    return u, np.array(largest)


def plot_square_wave():
    """Damping, dispersion and growth in an actual solution."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7), width_ratios=(1.35, 1))
    x = cell_centres()
    u0 = square_wave(x)
    period = int(round(N_CELLS / COURANT))
    left.plot(x, u0, color=C.gray, lw=1.2, drawstyle="steps-mid", label="exact")
    for scheme in ADVECTION_SCHEMES[1:]:
        u, _ = march_advection(u0, scheme, COURANT, period)
        left.plot(x, u, color=COLORS[scheme], lw=1.8, label=scheme)
    left.set(
        xlabel="x [m]",
        ylabel="u",
        title=f"Once around the domain, {period} steps at C = {COURANT}",
        xlim=(0, 0.75),
        ylim=(-0.45, 1.45),
    )
    left.legend(fontsize=10, loc="upper right")
    runs = (
        ("FTCS", COURANT, C.red, "-"),
        ("Upwind", UNSTABLE_COURANT, C.orange, "--"),
        ("Upwind", COURANT, C.orange, "-"),
    )
    for scheme, c, color, style in runs:
        _, largest = march_advection(u0, scheme, c, GROWTH_STEPS)
        right.semilogy(largest, style, color=color, label=f"{scheme}, C = {c}")
    right.set(xlabel="time step n", ylabel="largest |u|", title="Two ways to blow up")
    right.legend(fontsize=10, loc="upper left")
    fig.tight_layout()
    return fig


def plot_implicit():
    """What implicit schemes do to waves that a large step cannot resolve."""
    theta = np.linspace(1e-3, np.pi, 400)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
    curves = (
        ("FTCS", IMPLICIT_R, C.red),
        ("Crank-Nicolson", IMPLICIT_R, C.orange),
        ("BTCS", IMPLICIT_R, C.blue),
    )
    for scheme, r, color in curves:
        g = diffusion_amplification(scheme, theta, r)
        left.plot(theta, g, color=color, label=f"{scheme}, r = {r:g}")
    left.plot(theta, np.exp(-IMPLICIT_R * theta**2), ":", color=C.gray, label="exact")
    left.axhspan(-1, 1, color=C.light, alpha=0.35, lw=0)
    left.set(
        xlabel=r"phase angle per cell $\theta$",
        ylabel="G (real)",
        title="Only the shaded band is stable",
        ylim=(-2, 1.6),
    )
    left.set_xticks((0, np.pi / 2, np.pi), ("0", r"$\pi/2$", r"$\pi$"))
    left.legend(fontsize=10, loc="lower right")
    x = cell_centres()
    u0 = square_wave(x)
    steps = int(round(DIFFUSION_TIME * N_CELLS**2 / IMPLICIT_R))
    for scheme, r, color in curves[1:]:
        u = diffusion_march(u0, scheme, r, steps)
        right.plot(x, u, color=color, label=f"{scheme}, r = {r:g}")
    right.plot(x, exact_diffusion(u0, DIFFUSION_TIME), ":", color=C.gray, label="exact")
    right.set(
        xlabel="x [m]",
        ylabel="u",
        title=f"A square pulse after {steps} large steps",
        xlim=(0, 0.6),
        ylim=(-0.1, 1.45),
    )
    right.legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    theta = np.linspace(1e-6, np.pi, 2001)
    for scheme in ADVECTION_SCHEMES:
        g = np.abs(advection_amplification(scheme, theta, COURANT))
        print(
            f"{scheme:15s} C = {COURANT}: max |G| = {g.max():.4f}, |G(pi/2)| = "
            f"{abs(advection_amplification(scheme, np.pi / 2, COURANT)):.4f}, "
            f"phase speed ratio at theta = pi/4: {relative_phase_speed(scheme, np.pi / 4, COURANT):.4f}"
        )
    g = np.abs(advection_amplification("Upwind", theta, UNSTABLE_COURANT))
    print(f"Upwind          C = {UNSTABLE_COURANT}: max |G| = {g.max():.4f}")
    for r in DIFFUSION_NUMBERS:
        print(
            f"FTCS diffusion  r = {r}: G(pi) = {diffusion_amplification('FTCS', np.pi, r):.3f}"
        )
    for scheme in ("BTCS", "Crank-Nicolson"):
        print(
            f"{scheme:15s} r = {IMPLICIT_R:g}: G(pi) = {diffusion_amplification(scheme, np.pi, IMPLICIT_R):.3f}"
        )
    dx = 1.0 / N_CELLS
    print(
        f"Upwind numerical viscosity at C = {COURANT}, a = 1, dx = {dx}: {numerical_viscosity_upwind(1.0, dx, COURANT):.2e} m^2/s"
    )

    for r in ROUND_OFF_R:
        deviation = round_off_growth(r)[1]
        print(
            f"round-off after {ROUND_OFF_STEPS} steps at r = {r}: {deviation[-1]:.1e}"
        )

    figures = {
        "von_neumann_round_off.png": plot_round_off(),
        "von_neumann_amplification.png": plot_amplification(),
        "von_neumann_square_wave.png": plot_square_wave(),
        "von_neumann_implicit.png": plot_implicit(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
