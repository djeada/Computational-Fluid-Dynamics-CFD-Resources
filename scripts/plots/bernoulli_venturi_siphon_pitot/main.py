"""Apply Bernoulli's equation to a Venturi meter, a siphon and a Pitot tube.

The first two figures show pressure and speed along a tube; the third shows how far
the incompressible formula misreads the airspeed as the Mach number grows.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

RHO, G = 998.0, 9.81  # water density [kg/m^3], gravity [m/s^2]
P_ATM, P_VAPOUR = 101325.0, 2340.0  # atmosphere and vapour pressure at 20 C [Pa]
D_PIPE, D_THROAT = 0.10, 0.05  # Venturi diameters [m]
DROP = 20e3  # measured pressure difference [Pa]
CREST, OUTLET = 2.0, 3.0  # siphon crest above and outlet below the surface [m]


def venturi_speed(drop=DROP, d1=D_PIPE, d2=D_THROAT, rho=RHO):
    """Speed in the pipe from the pressure difference between pipe and throat."""
    return np.sqrt(2 * drop / (rho * ((d1 / d2) ** 4 - 1)))


def venturi_diameter(x):
    """Short entrance cone, throat and long diffuser over 0 <= x <= 0.6 m."""
    return np.interp(x, [0, 0.1, 0.2, 0.25, 0.5, 0.6], [D_PIPE, D_PIPE] + 2 * [D_THROAT] + 2 * [D_PIPE])  # fmt: skip


def siphon_path(crest=CREST, outlet=OUTLET, width=0.8, points=200):
    """Arc length, x and height of a tube: riser, half circle, down leg."""
    radius = width / 2
    dip = 0.5  # depth of the inlet below the surface [m]
    up = np.linspace(-dip, crest - radius, points)
    angle = np.linspace(np.pi, 0, points)
    down = np.linspace(crest - radius, -outlet, points)
    x = np.concatenate([0 * up, radius + radius * np.cos(angle), 0 * down + width])
    z = np.concatenate([up, crest - radius + radius * np.sin(angle), down])
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(x), np.diff(z)))])
    return s, x, z


def siphon_pressure(z, outlet=OUTLET):
    """Absolute pressure in a tube of constant bore, height z above the surface."""
    return P_ATM - RHO * G * (z + outlet)


def pitot_reading(mach, gamma=1.4):
    """Speed from sqrt(2(p0 - p)/rho) divided by the true speed."""
    ratio = (1 + (gamma - 1) / 2 * mach**2) ** (gamma / (gamma - 1))
    return np.sqrt(2 * (ratio - 1) / (gamma * mach**2))


def plot_venturi():
    x = np.linspace(0, 0.6, 601)
    d = venturi_diameter(x)
    speed = venturi_speed() * (D_PIPE / d) ** 2
    pressure = 0.5 * RHO * (speed[0] ** 2 - speed**2)
    fig, axes = plt.subplots(3, 1, figsize=(8.5, 6.6), sharex=True)
    axes[0].fill_between(x, -500 * d, 500 * d, color=C.blue, alpha=0.18, lw=0)
    for side in (-1, 1):
        axes[0].plot(x, side * 500 * d, color=C.ink, lw=2.5)
    axes[0].set(
        ylabel="radius [mm]", title="Narrow means fast, and fast means low pressure"
    )
    axes[0].grid(False)
    axes[1].plot(x, speed, color=C.orange)
    axes[1].set(ylabel="speed [m/s]", ylim=(0, 7.5))
    axes[2].plot(x, pressure / 1e3, color=C.blue)
    axes[2].set(ylabel=r"$p - p_1$ [kPa]", ylim=(-23, 3), xlabel="distance x [m]")
    fig.align_ylabels(axes)
    fig.tight_layout()
    return fig


def plot_siphon():
    s, x, z = siphon_path()
    pressure = siphon_pressure(z)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.8), width_ratios=(1, 1.7))
    left.fill_between([-1.4, 0.45], -1.2, 0, color=C.blue, alpha=0.18, lw=0)
    left.plot([-1.4, -1.4, 0.45, 0.45], [0.4, -1.2, -1.2, 0.4], color=C.ink, lw=2)
    left.plot(x, z, color=C.blue, lw=5)
    crest = np.argmax(z)
    left.plot(x[crest], z[crest], "o", color=C.orange, ms=8, zorder=5)
    left.text(x[crest], z[crest] + 0.2, "crest", ha="center", color=C.orange)
    left.text(0.95, -2.9, "outlet")
    left.set(
        ylabel="height above the surface [m]",
        xlim=(-1.6, 2),
        ylim=(-3.4, 2.7),
        title="A siphon",
        xticks=[],
    )
    right.plot(s, pressure / 1e3, color=C.blue)
    right.plot(s[crest], pressure[crest] / 1e3, "o", color=C.orange, ms=8)
    right.axhline(P_ATM / 1e3, color=C.gray, lw=1, ls="--")
    right.text(4.4, P_ATM / 1e3 + 2, "atmosphere", color=C.gray, ha="center")
    right.axhline(P_VAPOUR / 1e3, color=C.red, lw=1.5, ls="--")
    right.text(0.1, 5, "water boils below this", color=C.red)
    right.set(
        xlabel="distance along the tube [m]",
        ylabel="absolute pressure [kPa]",
        ylim=(0, 112),
        title="Half the atmosphere left at the crest",
    )
    fig.tight_layout()
    return fig


def plot_pitot():
    fig, ax = plt.subplots(figsize=(8, 4.5))
    mach = np.linspace(0.01, 1, 200)
    error = 100 * (pitot_reading(mach) - 1)
    ax.plot(mach, error, color=C.blue)
    ax.plot(0.3, 100 * (pitot_reading(0.3) - 1), "o", color=C.orange, ms=8)
    ax.annotate(
        "Mach 0.3: 1.1%",
        (0.3, 1.1),
        (0.2, 4),
        arrowprops={"arrowstyle": "-", "color": C.gray},
    )
    ax.set(
        xlabel="Mach number",
        ylabel="speed overestimated by [%]",
        xlim=(0, 1),
        ylim=(0, None),
        title="Constant density is a good assumption up to about Mach 0.3",
    )
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    v = venturi_speed()
    print(f"Venturi: V1 = {v:.3f} m/s, Q = {np.pi / 4 * D_PIPE**2 * v * 1e3:.2f} L/s")
    print(f"siphon crest: {siphon_pressure(CREST) / 1e3:.1f} kPa absolute")
    figures = {
        "bernoulli_venturi.png": plot_venturi(),
        "bernoulli_siphon.png": plot_siphon(),
        "bernoulli_pitot_error.png": plot_pitot(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
