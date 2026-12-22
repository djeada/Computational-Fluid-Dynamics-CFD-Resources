"""Compute the meniscus of water and of mercury in a glass tube, and its height.

The free surface in a round tube is found by integrating the Young-Laplace equation
from the axis to the wall and adjusting the height of its centre until it meets the
wall at the contact angle. The first figure draws both liquids to scale; the second
compares the exact height with Jurin's law for tubes of any width.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # [m/s^2]
TUBE_RADIUS = 2.0e-3  # inner radius of the drawn tube [m]
# name: surface tension [N/m], density [kg/m^3], contact angle with glass [deg]
LIQUIDS = {"water": (0.0728, 998.0, 0.0), "mercury": (0.485, 13534.0, 140.0)}


def capillary_length(sigma, rho, g=G):
    """Size at which surface tension and weight balance, sqrt(sigma/(rho g)) [m]."""
    return np.sqrt(sigma / (rho * g))


def jurin_height(radius, sigma, rho, theta_deg, g=G):
    """Capillary rise in a narrow tube, 2 sigma cos(theta)/(rho g r) [m]."""
    return 2 * sigma * np.cos(np.radians(theta_deg)) / (rho * g * radius)


def _march(apex, slope_angle):
    """Integrate the surface from the axis, at height ``apex``, to a given slope angle.

    Lengths are in capillary lengths. The slope angle psi is the independent
    variable: d(psi)/ds + sin(psi)/r = z, so ds/d(psi) = 1/(z - sin(psi)/r).
    """

    def rhs(psi, y):
        r, z = y
        ds = 1 / (z - np.sin(psi) / r) if r > 0 else 2 / apex
        return [np.cos(psi) * ds, np.sin(psi) * ds]

    # Close to the axis the surface is a sphere of radius 2/apex.
    start = 1e-6
    first = [2 / apex * np.sin(start), apex + 2 / apex * (1 - np.cos(start))]
    return solve_ivp(
        rhs, (start, slope_angle), first, rtol=1e-9, atol=1e-12, dense_output=True
    )


def meniscus(radius, sigma, rho, theta_deg, points=200):
    """Exact free surface in a tube standing in a wide dish.

    Returns distances from the axis r [m] and heights z [m] above the outside
    level. z[0] is the capillary rise, negative when the liquid is pushed down.
    """
    length = capillary_length(sigma, rho)
    slope_angle = np.radians(90.0 - theta_deg)  # inclination of the surface at the wall
    sign = np.sign(slope_angle)
    if abs(slope_angle) < 1e-9:  # a contact angle of 90 degrees leaves it flat
        return np.linspace(0, radius, points), np.zeros(points)
    target, size = abs(slope_angle), radius / length
    # Jurin's law overestimates the rise, and exp(-size) underestimates it.
    high = 2 * np.sin(target) / size
    low = high * 1e-2 * np.exp(-size)
    log_apex = brentq(
        lambda a: _march(np.exp(a), target).y[0, -1] - size, np.log(low), np.log(high)
    )
    solution = _march(np.exp(log_apex), target)
    r, z = solution.sol(np.linspace(solution.t[0], target, points))
    return length * r, sign * length * z


def draw_panel(ax, name, color, fill, radius=TUBE_RADIUS):
    """Draw one tube to scale, with the outside level at height zero."""
    sigma, rho, theta = LIQUIDS[name]
    r, z = meniscus(radius, sigma, rho, theta)
    r, z, wall = 1e3 * r, 1e3 * z, 1e3 * radius  # drawn in millimetres
    floor, reach = -7, 7
    ax.fill_between([-r[-1], *-r[::-1], *r], -5.5, [z[-1], *z[::-1], *z], color=fill)
    ax.plot(np.r_[-r[::-1], r], np.r_[z[::-1], z], color=color)
    for side in (-1, 1):
        x = [side * (wall + 0.35), side * reach]
        ax.fill_between(x, -5.5, 0, color=fill)
        ax.plot(x, [0, 0], color=color)
        ax.fill_between([side * wall, side * (wall + 0.35)], -5.5, 10, color=C.light)
    ax.fill_between([-reach, reach], floor, -5.5, color=fill)
    ax.plot([0, wall + 1.6], [z[0]] * 2, ":", color=C.gray, lw=1.5)
    ax.annotate(
        "", (wall + 1.2, z[0]), (wall + 1.2, 0),
        arrowprops={"arrowstyle": "<->", "color": C.orange, "lw": 1.5},
    )  # fmt: skip
    ax.text(wall + 1.5, z[0] / 2, rf"${z[0]:.1f}$ mm", color=C.orange, va="center")
    ax.set(xlim=(-reach, reach), ylim=(floor, 10), aspect="equal", xticks=[])
    ax.set_title(f"{name.capitalize()}: contact angle {theta:.0f}°")
    ax.spines["bottom"].set_visible(False)
    ax.grid(False)


def plot_menisci():
    """Create the two-panel figure and return it."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 5.6), sharey=True)
    draw_panel(left, "water", C.blue, BLUES(0.15))
    draw_panel(right, "mercury", C.gray, "#c9c9cf")
    left.set_ylabel("height above the outside level [mm]")
    fig.tight_layout()
    return fig


def plot_capillary_rise():
    """Exact rise and Jurin's law against tube radius."""
    radius = np.logspace(-4.3, -2, 60)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for (name, (sigma, rho, theta)), color in zip(LIQUIDS.items(), (C.blue, C.orange)):
        exact = [abs(meniscus(r, sigma, rho, theta)[1][0]) for r in radius]
        word = "rises" if theta < 90 else "is pushed down"
        ax.loglog(1e3 * radius, 1e3 * np.array(exact), color=color)
        jurin = abs(jurin_height(radius, sigma, rho, theta))
        ax.loglog(1e3 * radius, 1e3 * jurin, "--", color=color, lw=1.2)
        ax.plot([], [], color=color, label=f"{name} {word}")
    ax.plot([], [], "--", color=C.gray, lw=1.2, label="Jurin's law")
    ax.set(
        xlabel="tube radius [mm]",
        ylabel="height difference [mm]",
        title="Jurin's law holds until the tube is a few millimetres wide",
        ylim=(0.03, 500),
    )
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    for name, (sigma, rho, theta) in LIQUIDS.items():
        height = meniscus(TUBE_RADIUS, sigma, rho, theta)[1][0]
        simple = jurin_height(TUBE_RADIUS, sigma, rho, theta)
        print(f"{name}: exact {1e3 * height:.2f} mm, Jurin {1e3 * simple:.2f} mm")
    figures = {
        "meniscus_behavior.png": plot_menisci(),
        "capillary_rise.png": plot_capillary_rise(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
