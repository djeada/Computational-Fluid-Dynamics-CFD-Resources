"""Froude number of ships, and how dimensionless numbers compare and collapse flows.

Three figures: the length-based Froude number Fr = U/sqrt(g L) against speed for four
hull lengths, with hull speed and the rough start of planing; the drag of four very
different spheres, which becomes a single curve in dimensionless form; and the size
at which gravity, viscosity and surface tension begin to matter.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

G = 9.81  # gravitational acceleration, m/s^2
HULL_LENGTHS = [5, 10, 15, 20]  # m
V_MAX = 10.0  # m/s
FR_HULL_SPEED = 1.0 / np.sqrt(2.0 * np.pi)  # wave length 2 pi U^2 / g equals L
FR_PLANING = 1.0  # approximate onset of planing (length-based Froude number)

# Water at 20 C
RHO, MU, SIGMA = 998.0, 1.0e-3, 0.0728  # kg/m^3, Pa s, N/m

# name, diameter [m], fluid density [kg/m^3], viscosity [Pa s]
SPHERES = [
    ("40 mm ball in air", 40e-3, 1.204, 1.81e-5),
    ("0.1 mm droplet in air", 0.1e-3, 1.204, 1.81e-5),
    ("1 mm bead in water", 1e-3, 998.0, 1.0e-3),
    ("10 mm marble in glycerin", 10e-3, 1260.0, 1.49),
]


def froude_number(velocity, g, length):
    """Froude number U/sqrt(g L) for speed (m/s), gravity (m/s^2) and length (m)."""
    return velocity / np.sqrt(g * length)


def sphere_drag_coefficient(re):
    """Schiller-Naumann fit to measured drag of smooth spheres, for Re < 2e5."""
    re = np.asarray(re, dtype=float)
    return np.where(re < 1000, 24 / re * (1 + 0.15 * re**0.687), 0.44)


def sphere_drag(speed, diameter, rho, mu):
    """Drag force [N] on a smooth sphere."""
    coefficient = sphere_drag_coefficient(rho * speed * diameter / mu)
    return coefficient * rho * speed**2 / 2 * np.pi * diameter**2 / 4


def force_ratios(length, speed=1.0):
    """Return Re, We, Fr^2 and Bo of a water flow of size ``length`` [m]."""
    return {
        "Re": RHO * speed * length / MU,
        "We": RHO * speed**2 * length / SIGMA,
        "Fr2": speed**2 / (G * length),
        "Bo": RHO * G * length**2 / SIGMA,
    }


def plot_froude_number_vs_velocity(lengths=HULL_LENGTHS, g=G, v_max=V_MAX):
    """Plot the Froude number vs. velocity for a list of characteristic hull lengths."""
    velocities = np.linspace(0, v_max, 200)  # m/s
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    for length in lengths:
        (line,) = ax.plot(velocities, froude_number(velocities, g, length))
        ax.text(
            v_max + 0.1, froude_number(v_max, g, length), f"{length} m",
            color=line.get_color(), va="center",
        )  # fmt: skip
        v_hull = FR_HULL_SPEED * np.sqrt(g * length)
        ax.plot(v_hull, FR_HULL_SPEED, "o", color=line.get_color())
    for level, name, spot in (
        (FR_HULL_SPEED, rf"hull speed, $Fr$ = {FR_HULL_SPEED:.2f}", (7.1, 0.32)),
        (FR_PLANING, r"planing, $Fr \approx 1$", (0.1, 1.03)),
    ):
        ax.axhline(level, color=C.gray, ls="--", lw=1)
        ax.text(*spot, name, color=C.gray)
    ax.set(
        xlabel="speed [m/s]",
        ylabel="Froude number",
        title="A longer hull may go faster before it is trapped by its own wave",
        xlim=(0, v_max),
        ylim=(0, None),
    )
    return fig


def plot_similarity(spheres=SPHERES):
    """Drag of four spheres in physical and in dimensionless variables."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.7))
    speed = np.logspace(-2, 1, 60)
    re = np.logspace(-2, 5, 300)
    right.loglog(re, sphere_drag_coefficient(re), color=C.light, lw=6, zorder=0)
    for (name, size, rho, mu), marker in zip(spheres, "os^D"):
        force = sphere_drag(speed, size, rho, mu)
        (line,) = left.loglog(speed, force, label=name)
        pressure_area = rho * speed**2 / 2 * np.pi * size**2 / 4
        right.loglog(
            (rho * speed * size / mu)[::6], (force / pressure_area)[::6], marker,
            color=line.get_color(), ms=5,
        )  # fmt: skip
    left.set(
        xlabel="speed [m/s]", ylabel="drag force [N]", title="Four spheres, four curves"
    )
    left.set_ylim(1e-11, 3e4)
    right.set(
        xlabel=r"$Re = \rho V D/\mu$",
        ylabel=r"$C_D$",
        title="In dimensionless form: one curve",
    )
    left.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_size_and_forces():
    """Ratios of inertia to the other forces against size, for water at 1 m/s."""
    length = np.logspace(-6.5, 1.5, 200)
    ratios = force_ratios(length)
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    for key, color, label in (
        ("Re", C.blue, "Re: inertia / viscosity"),
        ("We", C.orange, "We: inertia / surface tension"),
        ("Fr2", C.aqua, r"$Fr^2$: inertia / gravity"),
        ("Bo", C.violet, "Bo: gravity / surface tension"),
    ):
        ax.loglog(length, ratios[key], color=color, label=label)
        log_ratio, log_length = np.log(ratios[key]), np.log(length)
        if key == "Fr2":  # the only one that falls; numpy.interp needs a rising x
            log_ratio, log_length = log_ratio[::-1], log_length[::-1]
        ax.plot(np.exp(np.interp(0, log_ratio, log_length)), 1, "o", color=color)
    ax.axhline(1, color=C.gray, lw=1, ls="--")
    ax.set(
        xlabel="size L [m]",
        ylabel="ratio of the two forces",
        title="Water at 1 m/s: size decides which force rules",
        xlim=(length[0], length[-1]),
        ylim=(1e-3, 1e8),
    )
    ax.legend(loc="upper left", fontsize=10)
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    figures = {
        "froude_number.png": plot_froude_number_vs_velocity(),
        "dynamic_similarity.png": plot_similarity(),
        "size_and_forces.png": plot_size_and_forces(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
