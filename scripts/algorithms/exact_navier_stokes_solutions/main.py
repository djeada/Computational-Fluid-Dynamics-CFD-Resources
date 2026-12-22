"""Evaluate exact solutions of the incompressible Navier-Stokes equations.

Covers steady flow between plates with a moving wall and a pressure gradient
(Couette-Poiseuille), a wall set suddenly in motion (Stokes' first problem), and
the start-up of pressure-driven channel flow, summed as a Fourier series.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erfc

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

NU_WATER = 1.0e-6  # kinematic viscosity of water [m^2/s]
NU_AIR = 1.5e-5  # kinematic viscosity of air [m^2/s]
CHANNEL = 2.0e-3  # gap of the start-up example [m]


def couette_poiseuille(eta, pressure):
    """u/U at eta = y/h, with pressure = G h^2/(2 mu U) and G = -dp/dx."""
    return eta + pressure * eta * (1 - eta)


def stokes_first(y, t, nu):
    """u/U above a wall that starts to slide with speed U at t = 0."""
    return erfc(y / (2 * np.sqrt(nu * t)))


def channel_startup(eta, tau, terms=60):
    """u/u_max in a channel after a pressure gradient is switched on.

    eta = y/h runs from 0 to 1 across the gap and tau = nu t/h^2.
    """
    eta = np.asarray(eta, float)
    u = 4 * eta * (1 - eta)
    for n in range(1, 2 * terms, 2):
        k = n * np.pi
        u = u - 32 / k**3 * np.sin(k * eta) * np.exp(-(k**2) * tau)
    return u


def plot_couette():
    fig, ax = plt.subplots(figsize=(8, 4.8))
    eta = np.linspace(0, 1, 200)
    cases = [
        (2, C.aqua, "pressure helps, P = 2"),
        (0, C.blue, "wall alone, P = 0"),
        (-1, C.orange, "pressure opposes, P = -1"),
        (-3, C.red, "strongly opposed, P = -3"),
    ]
    for pressure, color, label in cases:
        ax.plot(couette_poiseuille(eta, pressure), eta, color=color, label=label)
    ax.axvline(0, color=C.gray, lw=1)
    ax.set(
        xlabel="velocity u/U",
        ylabel="height y/h",
        xlim=(-0.6, 1.95),
        ylim=(0, 1),
        title="A straight line plus a parabola",
    )
    ax.legend(loc="lower right", fontsize=10)
    return fig


def plot_stokes_first():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    y = np.linspace(0, 0.03, 300)
    styles = zip((1, 10, 60), (C.blue, C.orange, C.aqua), ("o", "s", "^"))
    for k, (t, color, marker) in enumerate(styles):
        left.plot(stokes_first(y, t, NU_WATER), 1e3 * y, color=color, label=f"{t} s")
        eta = np.linspace(0.1 * k, 4, 14)
        u = stokes_first(eta * np.sqrt(NU_WATER * t), t, NU_WATER)
        right.plot(u, eta, marker, color=color, label=f"{t} s")
    eta = np.linspace(0, 4, 200)
    right.plot(erfc(eta / 2), eta, color=C.gray, lw=1, zorder=0)
    left.set(xlabel="u/U", ylabel="height y [mm]", ylim=(0, 30))
    left.set_title("Water above a sliding wall")
    right.set(xlabel="u/U", ylabel=r"$y/\sqrt{\nu t}$", ylim=(0, 4))
    right.set_title("In diffusion lengths: one curve")
    for ax in (left, right):
        ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_startup():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    eta = np.linspace(0, 1, 200)
    scale = CHANNEL**2 / NU_WATER
    colors = (C.blue, C.aqua, C.violet)
    for t, color in zip((0.1, 0.4, 1.0), colors):
        u = channel_startup(eta, t / scale)
        left.plot(u, 1e3 * CHANNEL * eta, color=color, label=f"t = {t} s")
    left.plot(
        4 * eta * (1 - eta), 1e3 * CHANNEL * eta, "--", color=C.gray, label="final"
    )
    left.set(
        xlabel=r"$u/u_{max}$",
        ylabel="y [mm]",
        xlim=(0, 1.55),
        title="Water in a 2 mm gap",
    )
    left.legend(loc="center right", fontsize=10)
    t = np.linspace(1e-3, 3, 300)
    centre = np.array([channel_startup(0.5, s / scale) for s in t])
    right.plot(t, centre, color=C.blue)
    right.axhline(0.95, color=C.gray, lw=1, ls="--")
    right.text(2.95, 0.88, "95%", color=C.gray, ha="right")
    right.plot(t, np.minimum(8 * t / scale, 1.2), ":", color=C.orange)
    right.text(0.75, 0.25, "dotted: without friction", color=C.orange)
    right.set(
        xlabel="time [s]",
        ylabel="centreline speed / final value",
        ylim=(0, 1.1),
        title="Friction stops the acceleration",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for name, nu in (("water", NU_WATER), ("air", NU_AIR)):
        print(
            f"{name}: 1% of the wall speed at {3.643 * np.sqrt(nu * 60) * 1e3:.1f} mm after 60 s"
        )
    figures = {
        "exact_couette_poiseuille.png": plot_couette(),
        "exact_stokes_first_problem.png": plot_stokes_first(),
        "exact_channel_startup.png": plot_startup(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
