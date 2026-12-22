"""Compute the Moody chart from the Colebrook equation and size a water pipe.

The friction factor comes from 64/Re in laminar flow and from an iterative solution
of the Colebrook equation in turbulent flow. The second figure uses it to find the
pressure gradient against speed and the pumping power against pipe diameter.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

RHO, MU = 998.0, 1.002e-3  # water at 20 C [kg/m^3], [Pa s]
RE_LAMINAR, RE_TURBULENT = 2300.0, 4000.0  # usual limits of the two regimes
ROUGHNESS = 4.5e-5  # commercial steel [m]


def colebrook(re, relative_roughness=0.0):
    """Darcy friction factor of turbulent flow, by Newton's method on 1/sqrt(f)."""
    re, eps = np.broadcast_arrays(np.asarray(re, float), relative_roughness)
    x = np.full(re.shape, 7.0)  # x = 1/sqrt(f)
    for _ in range(30):
        inner = eps / 3.7 + 2.51 * x / re
        residual = x + 2 * np.log10(inner)
        x = x - residual / (1 + 2 / np.log(10) * 2.51 / re / inner)
    return 1 / x**2


def haaland(re, relative_roughness=0.0):
    """Explicit approximation to the Colebrook equation."""
    return (-1.8 * np.log10((relative_roughness / 3.7) ** 1.11 + 6.9 / re)) ** -2


def friction_factor(re, relative_roughness=0.0):
    """64/Re below 2300, Colebrook above 4000, NaN in the unpredictable gap."""
    re = np.asarray(re, float)
    turbulent = colebrook(np.maximum(re, RE_TURBULENT), relative_roughness)
    f = np.where(re <= RE_LAMINAR, 64 / re, turbulent)
    return np.where((re > RE_LAMINAR) & (re < RE_TURBULENT), np.nan, f)


def pressure_gradient(speed, diameter, roughness=ROUGHNESS):
    """Pressure loss per metre of pipe [Pa/m] for water."""
    f = friction_factor(RHO * speed * diameter / MU, roughness / diameter)
    return f / diameter * RHO * speed**2 / 2


def pumping_power(flow, diameter, roughness=ROUGHNESS):
    """Hydraulic power per metre of pipe [W/m] at a given flow rate [m^3/s]."""
    speed = flow / (np.pi / 4 * diameter**2)
    return flow * pressure_gradient(speed, diameter, roughness)


def plot_moody():
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    laminar = np.array([600, RE_LAMINAR])
    ax.loglog(laminar, 64 / laminar, color=C.ink)
    ax.text(1100, 0.075, "laminar,\n$f = 64/Re$", color=C.ink)
    re = np.logspace(np.log10(RE_TURBULENT), 8, 300)
    colors = (C.red, C.orange, C.aqua, C.blue)
    names = (r"$\epsilon/D$ = 0.01", "0.001", "0.0001", "smooth")
    for eps, color, name in zip((1e-2, 1e-3, 1e-4, 0), colors, names):
        f = colebrook(re, eps)
        ax.loglog(re, f, color=color)
        ax.text(1.25e8, f[-1], name, color=color, va="center")
    ax.axvspan(RE_LAMINAR, RE_TURBULENT, color=C.light, alpha=0.6, lw=0)
    ax.text(3030, 0.0068, "transition", color=C.gray, ha="center", rotation=90)
    ax.set_yticks(
        [0.006, 0.01, 0.02, 0.04, 0.1], ["0.006", "0.01", "0.02", "0.04", "0.1"]
    )
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set(
        xlabel="Reynolds number $Re = VD/\\nu$",
        ylabel="friction factor f",
        xlim=(600, 1e8),
        ylim=(0.0055, 0.12),
        title="Roughness decides the friction at high Reynolds number",
    )
    return fig


def plot_design():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.5))
    speed = np.logspace(-2.3, 0.7, 600)
    left.loglog(speed, pressure_gradient(speed, 0.02), color=C.blue)
    left.text(0.05, 0.7, "laminar:\nslope 1", color=C.gray)
    left.text(0.1, 1500, "turbulent:\nslope near 2", color=C.gray)
    left.set(
        xlabel="mean speed [m/s]",
        ylabel="pressure loss [Pa/m]",
        title="Water in a 20 mm pipe",
    )
    diameter = np.linspace(0.06, 0.2, 300)
    power = 100 * pumping_power(0.0157, diameter) / 1e3
    right.semilogy(1e3 * diameter, power, color=C.blue)
    for d in (0.08, 0.1, 0.125):
        value = 100 * float(pumping_power(0.0157, d)) / 1e3
        right.plot(1e3 * d, value, "o", color=C.orange)
        right.text(1e3 * d + 3, value * 1.12, f"{value:.2g} kW", color=C.orange)
    right.set(
        xlabel="pipe diameter [mm]",
        ylabel="pumping power for 100 m [kW]",
        title="The same 15.7 L/s",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    re = RHO * 2 * 0.1 / MU
    print(
        f"Re = {re:.3g}: smooth f = {float(colebrook(re)):.5f}, Haaland {haaland(re):.5f}"
    )
    print(
        f"commercial steel, D = 0.1 m: f = {float(colebrook(re, ROUGHNESS / 0.1)):.5f}"
    )
    figures = {"moody_chart.png": plot_moody(), "moody_pipe_sizing.png": plot_design()}
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
