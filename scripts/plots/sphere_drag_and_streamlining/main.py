"""Plot the drag of a sphere, the fall of water drops and the best body thickness.

The sphere uses the published correlation of Morrison (2013), valid up to Re = 1e6;
the streamlined section uses Hoerner's form-factor formula.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

RHO_AIR, MU_AIR = 1.2, 1.81e-5  # air at 20 C
RHO_WATER, G = 998.0, 9.81
FRICTION = 0.004  # skin-friction coefficient of the streamlined section


def sphere_drag_coefficient(re):
    """Morrison (2013) correlation for a smooth sphere, Re <= 1e6."""
    re = np.asarray(re, float)
    a, b = re / 5.0, re / 2.63e5
    crisis = 0.411 * b**-7.94 / (1 + b**-8.0)
    return 24 / re + 2.6 * a / (1 + a**1.52) + crisis + re**0.80 / 461000


def terminal_velocity(diameter, density=RHO_WATER, rho=RHO_AIR, mu=MU_AIR):
    """Steady falling speed of a rigid sphere [m/s]."""

    def excess(v):
        area = np.pi * diameter**2 / 4
        cd = sphere_drag_coefficient(rho * v * diameter / mu)
        weight = (density - rho) * G * np.pi * diameter**3 / 6
        return 0.5 * rho * v**2 * cd * area - weight

    return brentq(excess, 1e-9, 100)


def stokes_velocity(diameter, density=RHO_WATER, rho=RHO_AIR, mu=MU_AIR):
    return (density - rho) * G * diameter**2 / (18 * mu)


def section_drag(thickness, friction=FRICTION):
    """Friction and pressure parts of C_d on frontal area, thickness = t/c."""
    skin = 2 * friction * (1 / thickness + 2)
    return skin, 2 * friction * 60 * thickness**3


def plot_sphere():
    fig, ax = plt.subplots(figsize=(8.4, 5))
    re = np.logspace(-1, 6, 600)
    ax.loglog(
        re, sphere_drag_coefficient(re), color=C.blue, label="Morrison's correlation"
    )
    low = np.logspace(-1, 2, 50)
    ax.loglog(low, 24 / low, "--", color=C.orange, label="Stokes: 24/Re")
    balls = [(0.25, "50 $\\mu$m droplet", 1.5), (1e5, "100 mm ball, 15 m/s", 1.5)]
    for value, name, lift in balls:
        cd = float(sphere_drag_coefficient(value))
        ax.plot(value, cd, "o", color=C.ink, ms=6)
        ax.text(value, cd * lift, name, ha="left" if value < 1 else "center")
    ax.annotate(
        "drag crisis", (3.3e5, 0.12), (1.5e4, 0.1), color=C.red,
        arrowprops={"arrowstyle": "->", "color": C.red},
    )  # fmt: skip
    ax.set(
        xlabel="Reynolds number $Re = VD/\\nu$",
        ylabel="drag coefficient $C_d$",
        ylim=(0.05, 400),
        title="Drag coefficient of a smooth sphere",
    )
    ax.legend(loc="upper right")
    return fig


def plot_drops():
    fig, ax = plt.subplots(figsize=(8, 4.7))
    d = np.logspace(-5, -2.7, 120)
    ax.loglog(
        1e3 * d,
        [terminal_velocity(x) for x in d],
        color=C.blue,
        label="full drag curve",
    )
    ax.loglog(1e3 * d, stokes_velocity(d), "--", color=C.orange, label="Stokes' law")
    ax.set(
        xlabel="drop diameter [mm]",
        ylabel="falling speed [m/s]",
        ylim=(1e-3, 200),
        title="Water drops in air: Stokes' law fails above 0.1 mm",
    )
    ax.legend(loc="upper left")
    return fig


def plot_streamlining():
    fig, ax = plt.subplots(figsize=(8, 4.7))
    t = np.linspace(0.06, 0.6, 300)
    skin, pressure = section_drag(t)
    ax.plot(t, skin, "--", color=C.aqua, label="friction")
    ax.plot(t, pressure, "--", color=C.orange, label="pressure")
    ax.plot(t, skin + pressure, color=C.blue, lw=2.5, label="total")
    best = t[np.argmin(skin + pressure)]
    ax.plot(best, sum(section_drag(best)), "o", color=C.ink, zorder=5)
    ax.text(best, 0.064, f"best: t/c = {best:.2f}", ha="center")
    ax.set(
        xlabel="thickness / length",
        ylabel="$C_d$ on frontal area",
        ylim=(0, 0.17),
        title="Too thin has too much skin, too thick has too much wake",
    )
    ax.legend(loc="upper center")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for re in (1e5, 5e5):
        print(
            f"sphere at Re = {re:.0e}: C_d = {float(sphere_drag_coefficient(re)):.3f}"
        )
    print(f"1 mm drop falls at {terminal_velocity(1e-3):.2f} m/s")
    figures = {
        "drag_sphere.png": plot_sphere(),
        "drag_falling_drops.png": plot_drops(),
        "drag_streamlining.png": plot_streamlining(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
