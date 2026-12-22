"""Newton's second law on curved paths: a car in a banked bend and orbits round the Earth.

A car in a bend of radius 150 m needs a force towards the centre. The forces on
it are drawn to scale at its highest safe speed, and the range of speeds without
sliding is computed against the bank angle for three friction coefficients. The
second figure launches a body horizontally at 400 km altitude at four speeds,
integrates its motion under gravity and shows the resulting fall, circle,
ellipse and escape.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon
from scipy.integrate import solve_ivp

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # (m/s^2)
CAR_MASS = 1500.0  # (kg)
BEND_RADIUS = 150.0  # (m)
BANK_DEG = 20.0  # (degrees)
FRICTION = 0.3  # static coefficient, low, as on a slippery road
GM_EARTH = 3.986e14  # (m^3/s^2)
EARTH_RADIUS = 6371e3  # (m)
LAUNCH_ALTITUDE = 400e3  # (m)


def bend_speeds(bank_deg, mu, radius=BEND_RADIUS, g=GRAVITY):
    """Lowest and highest speed (m/s) at which a car does not slide in a bend.

    v^2 = g R tan(beta -+ phi) with the angle of friction phi. The lower limit is
    0 where the car can stand still, the upper one infinite where friction and
    bank together exceed 90 degrees.
    """
    beta, phi = np.radians(bank_deg), np.arctan(mu)
    low = np.sqrt(radius * g * np.maximum(np.tan(beta - phi), 0.0))
    steep = beta + phi >= np.pi / 2.0
    tangent = np.where(steep, np.inf, np.tan(np.where(steep, 0.0, beta + phi)))
    return low, np.sqrt(radius * g * tangent)


def bend_forces(speed, bank_deg=BANK_DEG, mass=CAR_MASS, radius=BEND_RADIUS):
    """Normal force and friction (N) on a banked car; friction is positive down the bank."""
    beta = np.radians(bank_deg)
    inward = mass * speed**2 / radius
    weight = mass * GRAVITY
    normal = weight * np.cos(beta) + inward * np.sin(beta)
    friction = inward * np.cos(beta) - weight * np.sin(beta)
    return normal, friction


def circular_speed(r):
    """Speed of a circular orbit of radius r (m/s)."""
    return np.sqrt(GM_EARTH / r)


def orbit_elements(r, v):
    """Eccentricity and semi-major axis (m) after a horizontal launch at speed v.

    The semi-major axis is infinite at escape speed and negative beyond it.
    """
    q = v**2 * r / GM_EARTH  # 1 on a circle, 2 at escape
    axis = np.inf if np.isclose(q, 2.0, rtol=1e-12) else r / (2.0 - q)
    return abs(q - 1.0), axis


def orbit_period(axis):
    """Kepler's third law (s)."""
    return 2.0 * np.pi * np.sqrt(axis**3 / GM_EARTH)


def fly_orbit(v, duration, r=EARTH_RADIUS + LAUNCH_ALTITUDE, points=1200):
    """Integrate r'' = -GM r / |r|^3 from (0, r) with velocity (v, 0).

    Stops at the ground. Returns times and states (x, y, vx, vy).
    """

    def rhs(_t, s):
        pull = -GM_EARTH / np.hypot(s[0], s[1]) ** 3
        return [s[2], s[3], pull * s[0], pull * s[1]]

    def ground(_t, s):
        return np.hypot(s[0], s[1]) - EARTH_RADIUS

    ground.terminal = True
    sol = solve_ivp(
        rhs,
        (0.0, duration),
        [0.0, r, v, 0.0],
        method="DOP853",
        rtol=1e-10,
        atol=1e-3,
        events=ground,
        dense_output=True,
    )
    t = np.linspace(0.0, sol.t[-1], points)
    return t, sol.sol(t)


def draw_banked_car(ax):
    """Rear view of the car with its forces to scale at the highest safe speed."""
    beta = np.radians(BANK_DEG)
    # The centre of the bend is on the left: the road rises to the right.
    along = np.array([np.cos(beta), np.sin(beta)])  # up the bank
    normal = np.array([-np.sin(beta), np.cos(beta)])
    road = np.array([-2.6 * along, 2.6 * along])
    ax.add_patch(
        Polygon([*road, [road[1, 0], -1.35], [road[0, 0], -1.35]], color="0.9")
    )
    ax.plot(road[:, 0], road[:, 1], color=C.gray)
    body = [(-0.9, 0.25), (0.9, 0.25), (0.9, 0.85), (0.6, 1.4), (-0.6, 1.4)]
    body.append((-0.9, 0.85))
    ax.add_patch(
        Polygon([x * along + y * normal for x, y in body], fc="#dce9f8", ec=C.gray)
    )
    for x in (-0.65, 0.65):
        wheel = [(x - 0.13, 0), (x + 0.13, 0), (x + 0.13, 0.5), (x - 0.13, 0.5)]
        ax.add_patch(Polygon([a * along + b * normal for a, b in wheel], color="0.35"))
    speed = float(bend_speeds(BANK_DEG, FRICTION)[1])
    n, f = bend_forces(speed)
    weight = CAR_MASS * GRAVITY
    centre = 0.75 * normal
    scale = 1.55 / weight  # drawing metres per newton
    forces = (
        (np.array([0.0, -weight]), C.gray, f"weight {weight / 1e3:.1f} kN", (0.1, 0.0)),
        (n * normal, C.blue, f"road, normal {n / 1e3:.1f} kN", (0.1, 0.0)),
        (-f * along, C.orange, f"friction {f / 1e3:.1f} kN", (-1.5, -0.12)),
        (
            np.array([-CAR_MASS * speed**2 / BEND_RADIUS, 0.0]),
            C.red,
            f"sum {CAR_MASS * speed**2 / BEND_RADIUS / 1e3:.1f} kN",
            (-1.2, 0.18),
        ),
    )
    for vector, color, label, shift in forces:
        tip = centre + scale * vector
        style = {"arrowstyle": "-|>", "color": color, "lw": 2.5, "mutation_scale": 16}
        style |= {"shrinkA": 0, "shrinkB": 0}
        ax.annotate("", xy=tip, xytext=centre, arrowprops=style)
        ax.text(*(tip + shift), label, color=color, fontsize=11)
    ax.text(-2.55, 2.3, "to the centre\nof the bend", color=C.gray, fontsize=10)
    ax.annotate(
        "",
        xy=(-2.5, 2.15),
        xytext=(-1.6, 2.15),
        arrowprops={"arrowstyle": "->", "color": C.gray},
    )
    ax.set(xlim=(-2.7, 2.6), ylim=(-1.35, 2.9), aspect="equal")
    ax.set_title(f"At {3.6 * speed:.0f} km/h, about to slide outwards")
    ax.axis("off")


def plot_banked_bend():
    """Forces on the car, and safe speeds against the bank angle."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.9))
    draw_banked_car(left)
    bank = np.linspace(0.0, 45.0, 451)
    low, high = bend_speeds(bank, FRICTION)
    ideal = bend_speeds(bank, 0.0)[1]
    right.fill_between(bank, 3.6 * low, 3.6 * high, color=C.blue, alpha=0.15, lw=0)
    right.plot(bank, 3.6 * high, color=C.orange)
    right.plot(bank, 3.6 * ideal, color=C.blue)
    right.plot(bank, 3.6 * low, color=C.aqua)
    right.text(8.0, 118.0, "slides outwards", color=C.orange, ha="center")
    right.text(36.5, 45.0, "slides inwards", color=C.aqua, ha="center")
    right.text(27.0, 107.0, "no friction needed", color=C.blue, rotation=24)
    right.set(
        xlabel="bank angle (degrees)",
        ylabel="speed (km/h)",
        title=f"Safe speeds, friction coefficient {FRICTION:g}",
        xlim=(0.0, 45.0),
        ylim=(0.0, 200.0),
    )
    fig.tight_layout()
    return fig


def orbit_cases():
    """Launch speeds (m/s) with their integration times (s), colours and labels."""
    r = EARTH_RADIUS + LAUNCH_ALTITUDE
    circle, escape = circular_speed(r), np.sqrt(2.0) * circular_speed(r)
    fast = 9000.0
    return (
        (6000.0, 4000.0, C.red, "6000 m/s: falls back"),
        (circle, orbit_period(r), C.blue, f"{circle:.0f} m/s: circle"),
        (
            fast,
            orbit_period(orbit_elements(r, fast)[1]),
            C.aqua,
            "9000 m/s: ellipse",
        ),
        (escape, 9000.0, C.orange, f"{escape:.0f} m/s: gone"),
    )


def plot_orbits():
    """Four horizontal launches from the same point."""
    fig, ax = plt.subplots(figsize=(8.0, 6.4))
    ax.add_patch(plt.Circle((0.0, 0.0), EARTH_RADIUS / 1e6, color="#dce9f8"))
    ax.text(0.0, 0.0, "Earth", ha="center", va="center", color=C.gray)
    for speed, duration, color, label in orbit_cases():
        _, s = fly_orbit(speed, duration)
        ax.plot(s[0] / 1e6, s[1] / 1e6, color=color, label=label)
    top = (EARTH_RADIUS + LAUNCH_ALTITUDE) / 1e6
    ax.annotate(
        "",
        xy=(4.0, top),
        xytext=(0.0, top),
        arrowprops={"arrowstyle": "-|>", "color": C.ink, "lw": 2},
    )
    ax.plot(0.0, top, "o", color=C.ink, ms=7)
    ax.set(
        xlabel="$x$ (1000 km)",
        ylabel="$y$ (1000 km)",
        title="Same place, same direction, four speeds",
        xlim=(-13.0, 25.0),
        ylim=(-17.0, 13.0),
        aspect="equal",
    )
    ax.legend(loc="upper right", fontsize=11)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    low, high = bend_speeds(BANK_DEG, FRICTION)
    ideal = float(bend_speeds(BANK_DEG, 0.0)[1])
    flat = float(bend_speeds(0.0, FRICTION)[1])
    print(
        f"bend: {low:.2f} to {high:.2f} m/s on a {BANK_DEG:g} deg bank, "
        f"{ideal:.2f} m/s without friction, {flat:.2f} m/s at most on the flat"
    )
    n, f = bend_forces(high)
    print(f"at the highest speed: N = {n:.0f} N, friction = {f:.0f} N")
    r = EARTH_RADIUS + LAUNCH_ALTITUDE
    for speed, duration, _, label in orbit_cases():
        ecc, axis = orbit_elements(r, speed)
        t, s = fly_orbit(speed, duration)
        far = np.hypot(s[0], s[1])
        print(
            f"{label}: e = {ecc:.4f}, a = {axis / 1e3:.0f} km, "
            f"r from {far.min() / 1e3:.0f} to {far.max() / 1e3:.0f} km in {t[-1]:.0f} s"
        )
    finish_figures(
        {"banked_bend.png": plot_banked_bend(), "orbits.png": plot_orbits()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
