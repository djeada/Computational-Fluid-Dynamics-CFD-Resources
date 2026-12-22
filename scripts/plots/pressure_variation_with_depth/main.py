"""Pressure in a fluid at rest, the force it exerts, and how much it changes density.

Four figures: pressure against depth in water; the load on a submerged gate with its
centre of pressure; pressure against altitude in the atmosphere for three assumptions
about the air; and the density change caused by pressure in water and by speed in air.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # gravitational acceleration [m/s^2]
ATMOSPHERIC_PRESSURE = 101325.0  # [Pa]
WATER_DENSITY = 1000.0  # [kg/m^3]
BULK_MODULUS_WATER = 2.2e9  # [Pa]

R_AIR = 287.0  # gas constant of air [J/(kg K)]
GAMMA = 1.4  # ratio of specific heats of air
T_SEA_LEVEL = 288.15  # standard atmosphere [K]
LAPSE_RATE = 6.5e-3  # temperature drop per metre of height up to 11 km [K/m]

GATE_TOP, GATE_BOTTOM, GATE_WIDTH = 1.0, 3.0, 2.0  # [m]


def hydrostatic_pressure(
    depth, fluid_density, g, surface_pressure=ATMOSPHERIC_PRESSURE
):
    """Absolute pressure (Pa) at ``depth`` (m) below a free surface."""
    return surface_pressure + fluid_density * g * depth


def gate_load(top, bottom, width, fluid_density=WATER_DENSITY, g=G):
    """Net force [N] on a vertical rectangular gate and the depth [m] where it acts."""
    force = fluid_density * g * width * (bottom**2 - top**2) / 2
    moment = fluid_density * g * width * (bottom**3 - top**3) / 3
    return force, moment / force


def isothermal_pressure(height, temperature=T_SEA_LEVEL):
    """Pressure of an ideal gas at one temperature, p0 exp(-z/H) with H = RT/g."""
    return ATMOSPHERIC_PRESSURE * np.exp(-G * np.asarray(height) / R_AIR / temperature)


def standard_pressure(height):
    """Standard atmosphere up to 11 km, where temperature falls linearly."""
    ratio = 1 - LAPSE_RATE * np.asarray(height) / T_SEA_LEVEL
    return ATMOSPHERIC_PRESSURE * ratio ** (G / (R_AIR * LAPSE_RATE))


def stagnation_density_ratio(mach, gamma=GAMMA):
    """Density of a gas brought to rest without losses, over its density in motion."""
    return (1 + (gamma - 1) / 2 * np.asarray(mach) ** 2) ** (1 / (gamma - 1))


def plot_pressure_variation_with_depth(fluid_density=1000, g=9.81, max_depth=20):
    """Plot pressure against depth.

    fluid_density in kg/m^3, g in m/s^2, max_depth in m. Returns the figure.
    """
    depth = np.linspace(0, max_depth, 100)
    pressure = hydrostatic_pressure(depth, fluid_density, g) / 1e3
    surface = ATMOSPHERIC_PRESSURE / 1e3
    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.fill_betweenx(depth, 0, surface, color=C.light, alpha=0.5, lw=0)
    ax.fill_betweenx(depth, surface, pressure, color=BLUES(0.15), lw=0)
    ax.plot(pressure, depth, color=C.blue)
    ax.text(surface / 2, max_depth / 2, "the air\nabove", ha="center", color=C.gray)
    ax.text(
        surface + 0.28 * (pressure[-1] - surface), 0.8 * max_depth, "the water\nabove",
        ha="center", color=C.blue,
    )  # fmt: skip
    ax.set(
        xlabel="absolute pressure [kPa]",
        ylabel="depth [m]",
        title="Every ten metres of water weigh as much as the whole atmosphere",
        xlim=(0, None),
        ylim=(max_depth, 0),
    )
    return fig


def plot_gate():
    """Water pressure on a vertical gate, with the resultant force."""
    force, centre = gate_load(GATE_TOP, GATE_BOTTOM, GATE_WIDTH)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    floor, reach = GATE_BOTTOM + 0.3, 3.4
    ax.fill_between([-reach, 0], 0, floor, color=BLUES(0.12), lw=0)
    ax.plot([-reach, 0], [0, 0], color=C.blue)
    ax.plot([0, 0], [-0.4, floor], color=C.gray, lw=5)
    ax.plot([0, 0], [GATE_TOP, GATE_BOTTOM], color=C.ink, lw=9, solid_capstyle="butt")
    scale = 1.6 / (WATER_DENSITY * G * GATE_BOTTOM)  # drawn metres per pascal
    for h in np.linspace(GATE_TOP, GATE_BOTTOM, 9):
        p = WATER_DENSITY * G * h
        ax.annotate(
            "", (-0.05, h), (-0.05 - scale * p, h),
            arrowprops={"arrowstyle": "-|>", "color": C.blue, "lw": 1.5},
        )  # fmt: skip
    ends = scale * WATER_DENSITY * G * np.array([GATE_TOP, GATE_BOTTOM])
    ax.plot(-0.05 - ends, [GATE_TOP, GATE_BOTTOM], color=C.blue, lw=1.5)
    for h, name in zip((GATE_TOP, GATE_BOTTOM), ("9.8 kPa", "29.4 kPa")):
        shift = scale * WATER_DENSITY * G * h
        ax.text(-0.15 - shift, h, name, color=C.blue, ha="right", va="center")
    ax.annotate(
        "", (0.08, centre), (1.35, centre),
        arrowprops={"arrowstyle": "<|-", "color": C.orange, "lw": 3},
    )  # fmt: skip
    ax.text(
        1.45, centre, f"F = {force / 1e3:.1f} kN\nat {centre:.2f} m", color=C.orange,
        va="center",
    )  # fmt: skip
    middle = (GATE_TOP + GATE_BOTTOM) / 2
    ax.plot([0.12, 1.35], [middle, middle], "--", color=C.gray, lw=1)
    ax.text(1.45, middle - 0.24, "middle of the gate", color=C.gray, va="center")
    ax.set(
        xlim=(-reach, 3.2),
        ylim=(floor, -0.4),
        aspect="equal",
        xticks=[],
        ylabel="depth [m]",
        title="The load grows with depth, so its resultant sits below the middle",
    )
    ax.grid(False)
    ax.spines["bottom"].set_visible(False)
    return fig


def plot_atmosphere():
    """Pressure against altitude for constant density, constant T and falling T."""
    height = np.linspace(0, 11e3, 300)
    density = ATMOSPHERIC_PRESSURE / (R_AIR * T_SEA_LEVEL)
    constant = ATMOSPHERIC_PRESSURE - density * G * height
    keep = constant >= 0
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ax.plot(standard_pressure(height) / 1e3, height / 1e3, label="standard atmosphere")
    ax.plot(isothermal_pressure(height) / 1e3, height / 1e3, label="constant 15 °C")
    ax.plot(constant[keep] / 1e3, height[keep] / 1e3, label="constant density")
    ax.axhline(8.849, color=C.gray, lw=1, ls="--")
    ax.text(103, 9.05, "summit of Everest", color=C.gray, ha="right")
    ax.set(
        xlabel="pressure [kPa]",
        ylabel="altitude [km]",
        title="Air thins out as it rises, so the pressure fades slowly",
        xlim=(0, 105),
        ylim=(0, 11),
    )
    ax.legend(loc="upper right", bbox_to_anchor=(1, 0.78))
    return fig


def plot_compressibility():
    """Density change of water under pressure, and of air brought to rest."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    depth = np.linspace(0, 11, 200)  # km
    squeeze = WATER_DENSITY * G * 1e3 * depth / BULK_MODULUS_WATER
    left.plot(depth, 100 * squeeze)
    left.set(
        xlabel="depth of water [km]",
        ylabel="density increase [%]",
        title="Water: 5% at the deepest trench",
        xlim=(0, 11),
        ylim=(0, None),
    )
    mach = np.linspace(0, 1, 200)
    right.plot(mach, 100 * (stagnation_density_ratio(mach) - 1), label="exact")
    right.plot(mach, 50 * mach**2, "--", label=r"estimate $Ma^2/2$")
    at = 100 * (stagnation_density_ratio(0.3) - 1)
    right.plot([0.3, 0.3, 0], [0, at, at], ":", color=C.gray, lw=1.5)
    right.plot(0.3, at, "o", color=C.blue)
    right.text(0.33, at - 3.2, f"{at:.1f}% at Ma = 0.3", color=C.gray)
    right.set(
        xlabel="Mach number",
        ylabel="density increase when stopped [%]",
        title="Air: 5% at Mach 0.3",
        xlim=(0, 1),
        ylim=(0, None),
    )
    right.legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    figures = {
        "pressure_variation_with_depth.png": plot_pressure_variation_with_depth(),
        "gate_force.png": plot_gate(),
        "atmosphere_pressure.png": plot_atmosphere(),
        "compressibility.png": plot_compressibility(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
