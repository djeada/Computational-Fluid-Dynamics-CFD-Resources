"""Air driven through a pipe by friction: compressible flow against constant density.

Both models start from the same inlet state and use the same friction factor. The
compressible one is Fanno flow (adiabatic, perfect gas), solved exactly; the other
keeps the density constant. Two maps show the speed in the pipe on one colour
scale, with an assumed one-seventh-power profile across it, and two graphs compare
the mean speed and the pressure along the pipe.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats (air) [-]
R = 287.0  # gas constant of air [J/(kg K)]
DIAMETER = 0.05  # pipe diameter [m]
FRICTION_FACTOR = 0.02  # Darcy friction factor [-]
LENGTH = 13.0  # pipe length [m]; the flow would choke at 13.25 m
INLET_MACH = 0.3
INLET_TEMPERATURE = 300.0  # [K]
INLET_PRESSURE = 200e3  # [Pa]
PROFILE_EXPONENT = 1 / 7  # turbulent power-law velocity profile


def fanno_length(mach, gamma=GAMMA):
    """f_D L*/D: friction length left before the flow reaches Mach 1."""
    m2 = np.asarray(mach, dtype=float) ** 2
    ratio = (gamma + 1) * m2 / (2 + (gamma - 1) * m2)
    return (1 - m2) / (gamma * m2) + (gamma + 1) / (2 * gamma) * np.log(ratio)


def fanno_mach(friction_length, gamma=GAMMA):
    """Subsonic Mach number with a given f_D L*/D, by bisection (vectorised)."""
    friction_length = np.asarray(friction_length, dtype=float)
    if np.any(friction_length < 0):
        raise ValueError("the pipe is longer than its choking length")
    low = np.full(friction_length.shape, 1e-6)
    high = np.ones(friction_length.shape)
    for _ in range(80):
        middle = 0.5 * (low + high)
        slower = fanno_length(middle, gamma) > friction_length
        low = np.where(slower, middle, low)
        high = np.where(slower, high, middle)
    return 0.5 * (low + high)


def compressible_flow(x, gamma=GAMMA):
    """Mean speed [m/s], pressure [Pa] and density [kg/m^3] of Fanno flow at x [m]."""
    left = fanno_length(INLET_MACH) - FRICTION_FACTOR * np.asarray(x) / DIAMETER
    mach = fanno_mach(left)
    total = INLET_TEMPERATURE * (1 + 0.5 * (gamma - 1) * INLET_MACH**2)
    temperature = total / (1 + 0.5 * (gamma - 1) * mach**2)
    speed = mach * np.sqrt(gamma * R * temperature)
    inlet_speed = INLET_MACH * np.sqrt(gamma * R * INLET_TEMPERATURE)
    density = INLET_PRESSURE / (R * INLET_TEMPERATURE) * inlet_speed / speed
    return speed, density * R * temperature, density


def incompressible_flow(x, gamma=GAMMA):
    """The same three quantities at constant density (Darcy-Weisbach)."""
    x = np.asarray(x, dtype=float)
    density = INLET_PRESSURE / (R * INLET_TEMPERATURE)
    speed = INLET_MACH * np.sqrt(gamma * R * INLET_TEMPERATURE)
    drop = FRICTION_FACTOR * x / DIAMETER * 0.5 * density * speed**2
    return np.full_like(x, speed), INLET_PRESSURE - drop, np.full_like(x, density)


def profile(r, n=PROFILE_EXPONENT):
    """Power-law profile u/mean(u) at r = radius/pipe radius, mean over the area."""
    peak = (n + 1) * (n + 2) / 2
    return peak * (1 - np.abs(r)) ** n


def make_figure():
    """Two speed maps above two graphs along the pipe."""
    x = np.linspace(0, LENGTH, 600)
    r = np.linspace(-1, 1, 201)
    cases = (
        ("Constant density: the air keeps its speed", incompressible_flow(x), C.orange),
        ("Compressible: the air expands and speeds up", compressible_flow(x), C.blue),
    )
    top = profile(0.0) * cases[1][1][0].max()
    fig, axes = plt.subplot_mosaic(
        [["top", "top"], ["bottom", "bottom"], ["speed", "pressure"]],
        figsize=(10, 7.6), height_ratios=[1, 1, 2.4], layout="constrained",
    )  # fmt: skip
    for key, (title, (speed, _, _), _) in zip(("top", "bottom"), cases, strict=True):
        ax = axes[key]
        field = profile(r)[:, None] * speed
        image = ax.pcolormesh(
            x, 1e3 * r * DIAMETER / 2, field, cmap=BLUES, vmin=0, vmax=top,
            shading="gouraud", rasterized=True,
        )  # fmt: skip
        ax.set(title=title, ylabel="r [mm]", yticks=(-25, 0, 25))
        ax.grid(False)
    fig.colorbar(image, ax=[axes["top"], axes["bottom"]], label="speed [m/s]")
    names = ("constant density", "compressible")
    for name, (_, (speed, pressure, _), color) in zip(names, cases, strict=True):
        axes["speed"].plot(x, speed, color=color, label=name)
        axes["pressure"].plot(x, 1e-3 * pressure, color=color)
    axes["speed"].set(
        ylabel="mean speed [m/s]",
        ylim=(0, None),
        title="Speed: 2.5 times higher at the exit",
    )
    axes["pressure"].set(
        ylabel="pressure [kPa]",
        ylim=(0, 210),
        title="Pressure: falls nearly twice as far",
    )
    axes["speed"].legend(loc="upper left")
    for ax in axes.values():
        ax.set_xlim(0, LENGTH)
    for key in ("speed", "pressure"):
        axes[key].set_xlabel("distance along the pipe x [m]")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for name, model in (
        ("constant density", incompressible_flow),
        ("compressible", compressible_flow),
    ):
        speed, pressure, density = model(np.array([0.0, LENGTH]))
        print(
            f"{name}: speed {speed[0]:.1f} -> {speed[1]:.1f} m/s, pressure "
            f"{1e-3 * pressure[0]:.1f} -> {1e-3 * pressure[1]:.1f} kPa, density "
            f"{density[0]:.3f} -> {density[1]:.3f} kg/m^3"
        )
    figures = {"compressible_vs_incompressible.png": make_figure()}
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
