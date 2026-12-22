"""Plot three exact results of the energy equation for fluid flow.

Viscous heating between two plates, the temperature rise of a stream brought to
rest, and the balance of convection against conduction set by the Peclet number.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

MU_OIL, K_OIL = 0.29, 0.145  # viscosity [Pa s] and conductivity [W/(m K)] of an oil
GAP, SPEED = 0.5e-3, 2.0  # plate distance [m] and speed [m/s]
CP_AIR, CP_WATER = 1005.0, 4182.0  # specific heats [J/(kg K)]


def dissipation(speed=SPEED, gap=GAP, mu=MU_OIL):
    """Heat produced per unit volume in plane Couette flow [W/m^3]."""
    return mu * (speed / gap) ** 2


def heating(y, speed=SPEED, gap=GAP, mu=MU_OIL, k=K_OIL):
    """Temperature above two walls held at the same temperature [K]."""
    return dissipation(speed, gap, mu) * y * (gap - y) / (2 * k)


def couette_temperature(eta, brinkman):
    """(T - T_cold)/(T_hot - T_cold) with viscous heating, hot wall at eta = 1."""
    return eta + 0.5 * brinkman * eta * (1 - eta)


def stagnation_rise(speed, cp):
    return speed**2 / (2 * cp)


def convection_conduction(s, peclet):
    """Steady T from 0 to 1 over 0 <= s <= 1 with flow in the +s direction."""
    if peclet == 0:
        return np.asarray(s, float)
    s = np.asarray(s, float)
    return (np.exp(peclet * (s - 1)) - np.exp(-peclet)) / (1 - np.exp(-peclet))


def plot_heating():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    y = np.linspace(0, GAP, 200)
    for speed, color in ((1, C.aqua), (2, C.blue), (4, C.orange)):
        left.plot(heating(y, speed), 1e3 * y, color=color, label=f"{speed} m/s")
    left.set(xlabel="temperature rise [K]", ylabel="height in the gap [mm]")
    left.set(xlim=(0, 5.6), title="Oil film, both walls equally warm")
    left.legend(title="plate speed", loc="upper right", fontsize=10)
    eta = np.linspace(0, 1, 200)
    for brinkman, color in ((0, C.blue), (2, C.aqua), (8, C.orange)):
        theta = couette_temperature(eta, brinkman)
        right.plot(theta, eta, color=color, label=f"Br = {brinkman}")
    right.axvline(1, color=C.gray, lw=1, ls="--")
    right.set(
        xlabel=r"$(T - T_{cold})/(T_{hot} - T_{cold})$",
        ylabel="y/h",
        xlim=(0, 2.2),
        title="Upper wall hotter",
    )
    right.legend(loc="lower right", fontsize=10)
    fig.tight_layout()
    return fig


def plot_stagnation():
    fig, ax = plt.subplots(figsize=(8, 4.8))
    speed = np.logspace(0, 3.2, 200)
    ax.loglog(speed, stagnation_rise(speed, CP_AIR), color=C.blue, label="air")
    ax.loglog(speed, stagnation_rise(speed, CP_WATER), color=C.orange, label="water")
    for v, name in ((30, "car"), (250, "airliner"), (600, "supersonic jet")):
        rise = stagnation_rise(v, CP_AIR)
        ax.plot(v, rise, "o", color=C.ink, ms=6)
        ax.annotate(
            f"{name}, {rise:.{1 if rise < 1 else 0}f} K",
            (v, rise),
            (-8, 6),
            textcoords="offset points",
            ha="right",
        )
    ax.set(
        xlabel="speed [m/s]",
        ylabel=r"$V^2/2c_p$ [K]",
        title="Stopping a stream warms it, noticeably only at high speed",
    )
    ax.legend(loc="lower right")
    return fig


def plot_peclet():
    fig, ax = plt.subplots(figsize=(8, 4.6))
    s = np.linspace(0, 1, 400)
    for peclet, color in ((0, C.gray), (2, C.aqua), (10, C.blue), (50, C.orange)):
        ax.plot(
            s, convection_conduction(s, peclet), color=color, label=f"Pe = {peclet}"
        )
    ax.annotate(
        "", (0.42, 0.62), (0.12, 0.62), arrowprops={"arrowstyle": "->", "lw": 2}
    )
    ax.text(0.27, 0.65, "flow", ha="center")
    ax.set(
        xlabel="distance x/L",
        ylabel=r"$(T - T_0)/(T_L - T_0)$",
        title="A stream carries its temperature up to a thin layer",
    )
    ax.legend(loc="upper left", fontsize=10)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(f"dissipation {dissipation():.3g} W/m^3, peak rise {heating(GAP / 2):.3f} K")
    figures = {
        "energy_viscous_heating.png": plot_heating(),
        "energy_stagnation_temperature.png": plot_stagnation(),
        "energy_peclet_number.png": plot_peclet(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
