"""Show conservation of mass in a nozzle, a deforming parcel and a closed cylinder.

The nozzle flow comes from an axisymmetric stream function, the parcels are carried
by two linear velocity fields, and the gas under a piston follows the exact solution
of the one-dimensional continuity equation.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import BLUES, C, use_note_style

D_IN, D_OUT = 0.10, 0.04  # pipe and nozzle diameter [m]
V_IN = 2.0  # mean speed in the pipe [m/s]
LENGTH = 0.30  # drawn length [m]
STRETCH_RATE = 1.0  # a in u = a x [1/s]
L0, V_PISTON, RHO0 = 0.2, 0.5, 1.2  # cylinder length [m], speed [m/s], density


def nozzle_radius(x):
    """Smooth contraction from D_IN/2 to D_OUT/2 between x = 0.08 m and 0.22 m."""
    s = np.clip((np.asarray(x) - 0.08) / 0.14, 0, 1)
    return D_IN / 2 + (D_OUT - D_IN) / 2 * (3 * s**2 - 2 * s**3)


def nozzle_velocity(x, r):
    """Axial and radial velocity from the stream function V R0^2/2 (r/R(x))^2."""
    step = 1e-6
    radius = nozzle_radius(x)
    slope = (nozzle_radius(x + step) - nozzle_radius(x - step)) / (2 * step)
    axial = V_IN * (D_IN / 2 / radius) ** 2
    return axial, axial * r * slope / radius


def deform(square, t, incompressible=True, a=STRETCH_RATE):
    """Carry points with u = a x and either v = -a y or v = 0 for a time t."""
    x, y = square
    return x * np.exp(a * t), y * np.exp(-a * t) if incompressible else y


def polygon_area(x, y):
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def piston_density(t):
    """Uniform density in a cylinder whose length shrinks at V_PISTON."""
    return RHO0 * L0 / (L0 - V_PISTON * t)


def plot_nozzle():
    fig, ax = plt.subplots(figsize=(9, 3.9))
    x = np.linspace(0, LENGTH, 400)
    s = np.linspace(-1, 1, 81)
    X, S = np.meshgrid(x, s)
    R = nozzle_radius(X) * S
    speed = np.hypot(*nozzle_velocity(X, R))
    filled = ax.contourf(X, 1e3 * R, speed, np.linspace(0, 14, 15), cmap=BLUES)
    fig.colorbar(filled, ax=ax, label="speed [m/s]")
    for fraction in np.sqrt(np.linspace(0, 1, 6))[1:-1]:
        for side in (-1, 1):
            ax.plot(x, 1e3 * side * fraction * nozzle_radius(x), color="white", lw=1)
    for side in (-1, 1):
        ax.plot(x, 1e3 * side * nozzle_radius(x), color=C.ink, lw=3)
    for number, station in ((1, 0.04), (2, 0.26)):
        half = 1e3 * nozzle_radius(station)
        ax.plot([station] * 2, [-half, half], "--", color=C.orange)
        ax.text(station, half + 4, f"section {number}", color=C.orange, ha="center")
    ax.set(
        xlabel="distance along the axis x [m]",
        ylabel="radius [mm]",
        ylim=(-62, 66),
        title="Less than half the diameter, more than six times the speed",
    )
    ax.grid(False)
    return fig


def plot_parcels():
    """The same square carried by a divergence-free and a diverging flow."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.1), sharex=True, sharey=True)
    corner = np.linspace(0, 1, 30)
    side = np.concatenate([corner, 0 * corner + 1, corner[::-1], 0 * corner])
    square = (0.5 + side, 0.5 + np.roll(side, 30))
    titles = ("v = -ay: area kept, density constant", "v = 0: area grows, gas thins")
    X, Y = np.meshgrid(np.linspace(0.2, 4.3, 10), np.linspace(0.2, 1.8, 6))
    for ax, incompressible, title in zip(axes, (True, False), titles):
        V = -Y if incompressible else 0 * Y
        ax.quiver(X, Y, X, V, color=C.light, scale=60, width=0.004)
        for t, color in ((0, C.blue), (0.5, C.aqua), (1.0, C.orange)):
            x, y = deform(square, t, incompressible)
            area = polygon_area(x, y)
            ax.fill(x, y, color=color, alpha=0.25)
            ax.plot(x, y, color=color, label=f"t = {t:g} s: area {area:.2f}")
        ax.set(xlabel="x [m]", title=title, xlim=(0, 4.5), ylim=(0, 2.6))
        ax.legend(loc="upper right", fontsize=10)
    axes[0].set_ylabel("y [m]")
    fig.tight_layout()
    return fig


def plot_piston():
    """Particle paths in the x-t plane and the density of the squeezed gas."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.1))
    t = np.linspace(0, 0.3, 200)
    length = L0 - V_PISTON * t
    for fraction in np.linspace(0.125, 0.875, 7):
        left.plot(1e3 * fraction * length, t, color=C.blue, lw=1.2)
    left.plot(1e3 * length, t, color=C.ink, lw=3)
    left.text(153, 0.115, "piston", color=C.ink)
    left.set(
        xlabel="position x [mm]",
        ylabel="time [s]",
        xlim=(0, 210),
        ylim=(0, 0.3),
        title="Gas between piston and end wall",
    )
    right.plot(t, piston_density(t), color=C.blue)
    right.plot(0.2, piston_density(0.2), "o", color=C.orange, ms=8)
    right.text(0.188, 2.5, "half the length,\ntwice the density", ha="right")
    right.set(
        xlabel="time [s]",
        ylabel=r"density $\rho$ [kg/m$^3$]",
        ylim=(0, 5),
        title="Its density rises ever faster",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    v_out = nozzle_velocity(LENGTH, 0)[0]
    print(
        f"nozzle: {V_IN} m/s -> {v_out:.2f} m/s, Q = {np.pi / 4 * D_IN**2 * V_IN:.5f}"
    )
    figures = {
        "mass_conservation_nozzle.png": plot_nozzle(),
        "mass_conservation_parcels.png": plot_parcels(),
        "mass_conservation_piston.png": plot_piston(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
