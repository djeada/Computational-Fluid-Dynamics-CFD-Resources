"""How the form and the type of a flow equation show up in its solutions.

Moves a shock of the Burgers equation with the conservative and with the primitive
form of the same upwind scheme, and compares both with the exact shock speed. It then
releases one small disturbance into the wave equation, the diffusion equation and
Laplace's equation, to show which part of the domain each type of equation reaches.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

U_LEFT, U_RIGHT = 1.2, 0.2  # velocities on both sides of the shock [m/s]
X_SHOCK = 0.2  # initial shock position [m]
T_END = 0.8  # [s]
COURANT = 0.8  # U_LEFT dt / dx
N_CELLS = 100
N_REFINE = (50, 100, 200, 400, 800)

WAVE_SPEED = 1.0  # [m/s]
DIFFUSIVITY = 0.02  # [m^2/s]
PULSE_WIDTH = 0.05  # standard deviation of the initial disturbance [m]


def exact_shock_speed(left=U_LEFT, right=U_RIGHT):
    """Jump of the flux u^2/2 divided by the jump of u."""
    return 0.5 * (left + right)


def march_burgers(form, n=N_CELLS, t_end=T_END, left=U_LEFT, right=U_RIGHT):
    """Upwind solution of the inviscid Burgers equation for a step moving right.

    ``conservative`` differences the flux u^2/2, ``primitive`` differences u and
    multiplies by the local u. Both are first-order and agree where u is smooth.
    """
    if form not in ("conservative", "primitive"):
        raise ValueError(f"unknown form: {form}")
    dx = 1.0 / n
    x = (np.arange(n) + 0.5) * dx
    u = np.where(x < X_SHOCK, left, right)
    steps = int(np.ceil(t_end * left / (COURANT * dx)))
    dt = t_end / steps
    for _ in range(steps):
        upwind = np.concatenate(([left], u[:-1]))
        if form == "conservative":
            u = u - dt / dx * 0.5 * (u**2 - upwind**2)
        else:
            u = u - dt / dx * u * (u - upwind)
    return x, u


def shock_position(u, left=U_LEFT, right=U_RIGHT):
    """Position of the step that holds the same amount of u on the unit domain."""
    return (np.mean(u) - right) / (left - right)


def wave_pulse(x, t):
    """d'Alembert solution: half of the pulse travels each way."""
    ahead = np.exp(-((x - WAVE_SPEED * t) ** 2) / (2 * PULSE_WIDTH**2))
    back = np.exp(-((x + WAVE_SPEED * t) ** 2) / (2 * PULSE_WIDTH**2))
    return 0.5 * (ahead + back)


def diffusion_pulse(x, t):
    """The same pulse spreading by diffusion."""
    variance = PULSE_WIDTH**2 + 2 * DIFFUSIVITY * t
    return PULSE_WIDTH / np.sqrt(variance) * np.exp(-(x**2) / (2 * variance))


def laplace_pulse(n=161, sweeps=4000, width=PULSE_WIDTH):
    """Laplace's equation on a square whose lower side carries the pulse.

    The other three sides are held at zero. Red-black SOR with the optimal factor.
    """
    x = np.linspace(-1.0, 1.0, n)
    phi = np.zeros((n, n))  # phi[i, j] at (x_i, y_j), y from 0 to 2
    phi[:, 0] = np.exp(-(x**2) / (2 * width**2))
    omega = 2.0 / (1.0 + np.sin(np.pi / (n - 1)))
    i, j = np.meshgrid(np.arange(1, n - 1), np.arange(1, n - 1), indexing="ij")
    colours = [(i + j) % 2 == c for c in (0, 1)]
    for _ in range(sweeps):
        largest = 0.0
        for mask in colours:
            inner = phi[1:-1, 1:-1]
            mean = 0.25 * (
                phi[2:, 1:-1] + phi[:-2, 1:-1] + phi[1:-1, 2:] + phi[1:-1, :-2]
            )
            change = omega * (mean - inner) * mask
            inner += change
            largest = max(largest, np.max(np.abs(change)))
        if largest < 1e-10:
            break
    return x, x + 1.0, phi


def plot_forms():
    """The shock in the right and in the wrong place."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    exact = X_SHOCK + exact_shock_speed() * T_END
    left.plot([0, exact, exact, 1], [U_LEFT, U_LEFT, U_RIGHT, U_RIGHT], color=C.gray)
    left.text(0.03, 1.24, "exact", color=C.gray)
    cases = (("conservative", C.blue, "o"), ("primitive", C.red, "s"))
    for form, color, marker in cases:
        x, u = march_burgers(form)
        left.plot(x, u, marker + "-", color=color, ms=3, lw=1.4, label=f"{form} form")
        errors = []
        for n in N_REFINE:
            errors.append(shock_position(march_burgers(form, n)[1]) - exact)
        right.semilogx(
            N_REFINE, errors, marker + "-", color=color, label=f"{form} form"
        )
    left.set(
        xlabel="x [m]",
        ylabel="u [m/s]",
        title=f"The shock after {T_END} s",
        ylim=(0, 1.4),
    )
    left.legend(fontsize=11, loc="lower left")
    right.axhline(0, color=C.gray, lw=1)
    right.set_xticks(N_REFINE, [str(n) for n in N_REFINE])
    right.xaxis.set_minor_formatter(NullFormatter())
    right.set(
        xlabel="number of cells",
        ylabel="error of the shock position [m]",
        title="Refinement does not repair the wrong form",
        ylim=(-0.2, 0.05),
    )
    right.legend(fontsize=11, loc="center right")
    fig.tight_layout()
    return fig


def plot_types():
    """Where one disturbance is felt."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.8), layout="constrained")
    x = np.linspace(-1, 1, 401)
    t = np.linspace(0, 1, 201)
    xx, tt = np.meshgrid(x, t)
    levels = [1e-4, 1e-3, 1e-2, 1e-1, 1]
    panels = (
        ("Waves: only along rays", x, t, wave_pulse(xx, tt), "time t [s]"),
        ("Diffusion: everywhere, later", x, t, diffusion_pulse(xx, tt), "time t [s]"),
    )
    for ax, (title, a, b, field, ylabel) in zip(axes, panels):
        mesh = ax.pcolormesh(a, b, np.log10(np.maximum(field, 1e-6)), cmap=BLUES)
        mesh.set_clim(-5, 0)
        ax.contour(a, b, field, levels=[1e-2], colors=[C.orange], linewidths=1.8)
        ax.set(title=title, xlabel="x [m]", ylabel=ylabel)
    a, b, phi = laplace_pulse()
    half = b <= 1.0
    field = phi[:, half].T
    mesh = axes[2].pcolormesh(a, b[half], np.log10(np.maximum(field, 1e-6)), cmap=BLUES)
    mesh.set_clim(-5, 0)
    axes[2].contour(a, b[half], field, levels=[1e-2], colors=[C.orange], linewidths=1.8)
    axes[2].set(title="Laplace: everywhere, at once", xlabel="x [m]", ylabel="y [m]")
    for ax in axes:
        ax.grid(False)
    bar = fig.colorbar(mesh, ax=axes, label="size of the disturbance", pad=0.02)
    bar.set_ticks(np.log10([1e-5] + levels[:-1] + [1]))
    bar.set_ticklabels(
        [r"$10^{-5}$", r"$10^{-4}$", r"$10^{-3}$", r"$10^{-2}$", r"$10^{-1}$", "1"]
    )
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    exact = X_SHOCK + exact_shock_speed() * T_END
    print(f"exact shock speed {exact_shock_speed():.3f} m/s, position {exact:.3f} m")
    for form in ("conservative", "primitive"):
        for n in N_REFINE:
            position = shock_position(march_burgers(form, n)[1])
            speed = (position - X_SHOCK) / T_END
            print(
                f"  {form:12s} N = {n:3d}: position {position:.4f} m, speed {speed:.4f}"
            )
    still = shock_position(march_burgers("primitive", left=1.0, right=0.0)[1], 1.0, 0.0)
    print(f"  primitive form with u = 0 ahead: position {still:.4f} m, it never moves")
    for t in (0.1, 1.0):
        print(
            f"disturbance at x = 0.5 m, t = {t} s: wave {wave_pulse(0.5, t):.1e}, "
            f"diffusion {diffusion_pulse(0.5, t):.1e}"
        )
    figures = {
        "conservation_form.png": plot_forms(),
        "pde_types.png": plot_types(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
