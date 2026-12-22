"""Rolling wheels, a loop, a sliding bowling ball and a falling rod in closed form.

Four small problems of rigid-body motion are solved with exact formulas. The
velocities in a rolling wheel follow from its instantaneous centre. Round
bodies on a slope and a bowling ball that starts without spin show what
friction does while rolling and while slipping. A body in a loop of given
radius shows when the track stops pushing, with the free flight that follows.
A rod that swings down about its end shows points that fall faster than g and
the force in the pivot.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # (m/s^2)
WHEEL_RADIUS = 0.3  # (m)
WHEEL_SPEED = 3.0  # speed of the centre (m/s)
SLOPE_FRICTION = 0.3  # static and kinetic coefficient of the slope
SHAPES = {"hoop": 1.0, "solid cylinder": 0.5, "solid ball": 0.4}  # I_G / (m R^2)
BOWL_SPEED = 8.0  # speed at which the bowling ball is released, without spin (m/s)
BOWL_FRICTION = 0.08  # assumed kinetic coefficient on the oiled lane
LOOP_RADIUS = 0.5  # (m)
LOOP_HEIGHTS = (1.5, 1.8, 2.2, 2.5)  # release heights in units of the radius
ROD_LENGTH = 1.2  # (m)
ROD_MASS = 3.0  # (kg)


def wheel_velocity(x, y, speed=WHEEL_SPEED, radius=WHEEL_RADIUS):
    """Velocity of the wheel point at (x, y) from the contact point, rolling to +x."""
    omega = speed / radius  # clockwise
    return omega * np.asarray(y), -omega * np.asarray(x)


def slope_motion(angle_deg, kappa, mu=SLOPE_FRICTION, g=GRAVITY):
    """Acceleration (m/s^2) and friction over weight of a round body on a slope.

    kappa = I_G / (m R^2). The body rolls as long as the friction this takes stays
    below mu times the normal force, and slips with friction mu N beyond.
    """
    theta = np.radians(angle_deg)
    needed = kappa / (1.0 + kappa) * np.sin(theta)
    available = mu * np.cos(theta)
    friction = np.minimum(needed, available)
    return g * (np.sin(theta) - friction), friction


def slip_angle(kappa, mu=SLOPE_FRICTION):
    """Slope angle (degrees) beyond which a body with kappa slips."""
    return np.degrees(np.arctan(mu * (1.0 + kappa) / kappa))


def bowling_ball(t, v0=BOWL_SPEED, mu=BOWL_FRICTION, kappa=0.4, g=GRAVITY):
    """Speed v and rim speed omega R (m/s) of a ball released sliding without spin."""
    t = np.asarray(t, dtype=float)
    slide = np.minimum(t, rolling_start(v0, mu, kappa, g))
    return v0 - mu * g * slide, mu * g * slide / kappa


def rolling_start(v0=BOWL_SPEED, mu=BOWL_FRICTION, kappa=0.4, g=GRAVITY):
    """Time (s) at which the sliding ball begins to roll."""
    return v0 / (mu * g) * kappa / (1.0 + kappa)


def loop_force(angle, height_ratio):
    """Push of the track over the weight, at an angle (rad) from the bottom of the loop.

    For a small body that slides without friction from rest at height_ratio * R.
    Negative values mean that the track would have to pull.
    """
    return 2.0 * height_ratio - 2.0 + 3.0 * np.cos(angle)


def loop_end(height_ratio):
    """(outcome, angle in rad): 'loops', 'leaves' the track, or 'swings' back."""
    if height_ratio >= 2.5:
        return "loops", 2.0 * np.pi
    if height_ratio > 1.0:
        return "leaves", np.arccos((2.0 - 2.0 * height_ratio) / 3.0)
    return "swings", np.arccos(1.0 - height_ratio)


def flight_after_leaving(height_ratio, radius=LOOP_RADIUS, g=GRAVITY, points=60):
    """Free flight from the point of leaving until the body meets the circle again.

    Coordinates are measured from the centre of the loop.
    """
    _, angle = loop_end(height_ratio)
    speed = np.sqrt(2.0 * g * radius * (height_ratio - 1.0 + np.cos(angle)))
    start = radius * np.array([np.sin(angle), -np.cos(angle)])
    v = speed * np.array([np.cos(angle), np.sin(angle)])
    # |start + v t - g t^2 / 2|^2 = R^2 has a triple root at t = 0; the fourth:
    t_end = 4.0 * v[1] / g
    t = np.linspace(0.0, t_end, points)
    return start[0] + v[0] * t, start[1] + v[1] * t - 0.5 * g * t**2


def falling_rod(angle_deg, length=ROD_LENGTH, mass=ROD_MASS, g=GRAVITY):
    """Rod pinned at one end, released level, after it has turned by angle_deg.

    Returns omega (rad/s), alpha (rad/s^2) and the pin force along and across the
    rod (N), the first pointing from the rod to the pin, the second upwards.
    """
    phi = np.radians(angle_deg)
    omega = np.sqrt(3.0 * g * np.sin(phi) / length)
    alpha = 1.5 * g * np.cos(phi) / length
    along = mass * g * np.sin(phi) + 0.5 * mass * omega**2 * length
    across = mass * g * np.cos(phi) - 0.5 * mass * alpha * length
    return omega, alpha, along, across


def plot_wheel():
    """Velocities in a rolling wheel and the paths of three of its points."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.3), gridspec_kw={"width_ratios": [1.0, 1.75]}
    )
    r = WHEEL_RADIUS
    left.add_patch(plt.Circle((0.0, r), r, fc="0.95", ec=C.gray, lw=2))
    left.axhline(0.0, color=C.gray, lw=2)
    angles = np.radians(np.arange(0, 360, 45))
    x = np.r_[r * np.sin(angles), 0.0]
    y = np.r_[r + r * np.cos(angles), r]
    u, v = wheel_velocity(x, y)
    for xi, yi in zip(x, y):
        left.plot([0.0, xi], [0.0, yi], color=C.light, lw=1, zorder=1)
    scale = {"angles": "xy", "scale_units": "xy", "scale": 18.0, "width": 0.009}
    left.quiver(x, y, u, v, color=C.blue, zorder=3, **scale)
    left.plot(0.0, 0.0, "o", color=C.red, ms=8, zorder=4)
    left.text(0.03, -0.075, "at rest", color=C.red)
    left.text(0.17, 0.625, f"{2 * WHEEL_SPEED:g} m/s", color=C.blue)
    left.text(0.02, 0.32, f"{WHEEL_SPEED:g} m/s", color=C.blue, va="bottom")
    left.set(xlim=(-0.4, 0.62), ylim=(-0.12, 0.72), aspect="equal")
    left.set_title("Turning about the point of contact")
    left.axis("off")

    turn = np.linspace(0.0, 4.0 * np.pi, 600)
    for fraction, color, label in (
        (1.0, C.blue, "rim"),
        (0.5, C.orange, "halfway out"),
        (0.0, C.gray, "centre"),
    ):
        px = r * turn - fraction * r * np.sin(turn)
        py = r - fraction * r * np.cos(turn)
        right.plot(px, py, color=color, label=label)
    right.axhline(0.0, color=C.gray, lw=2)
    right.set(
        xlabel="distance rolled (m)",
        ylabel="height (m)",
        title="The rim stops for an instant at every touchdown",
        ylim=(-0.05, 0.95),
        aspect="equal",
    )
    right.legend(loc="upper center", ncol=3, fontsize=10)
    fig.tight_layout()
    return fig


def plot_friction():
    """Acceleration on a slope, and the bowling ball that slides and then rolls."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    angle = np.linspace(0.0, 60.0, 601)
    colors = (C.orange, C.blue, C.aqua)
    for (name, kappa), color in zip(SHAPES.items(), colors):
        left.plot(angle, slope_motion(angle, kappa)[0], color=color, label=name)
        limit = slip_angle(kappa)
        left.plot(limit, slope_motion(limit, kappa)[0], "o", color=color, ms=7)
    left.plot(angle, GRAVITY * np.sin(np.radians(angle)), ":", color=C.gray)
    left.text(20.5, 4.6, "no friction", color=C.gray, rotation=33)
    left.set(
        xlabel="slope (degrees)",
        ylabel=r"acceleration (m/s$^2$)",
        title="Beyond the dots they slip, and all are equal",
        xlim=(0.0, 60.0),
        ylim=(0.0, 9.0),
    )
    left.legend(loc="upper left", fontsize=11)
    start = rolling_start()
    t = np.linspace(0.0, 4.5, 451)
    v, rim = bowling_ball(t)
    right.plot(t, v, color=C.blue)
    right.plot(t, rim, "--", color=C.orange)
    right.axvline(start, color=C.gray, lw=1, ls=":")
    right.text(0.6, 7.75, "speed of the centre", color=C.blue)
    right.text(1.75, 1.5, "speed of the rim\nabout the centre", color=C.orange)
    right.text(start - 0.1, 0.3, "slides", color=C.gray, ha="right")
    right.text(start + 0.1, 0.3, "rolls", color=C.gray)
    right.set(
        xlabel="time (s)",
        ylabel="speed (m/s)",
        title="A bowling ball always ends at 5/7 of its speed",
        xlim=(0.0, 4.5),
        ylim=(0.0, 9.0),
    )
    fig.tight_layout()
    return fig


def plot_loop():
    """Paths for low release heights, and the push of the track."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.0, 4.9), gridspec_kw={"width_ratios": [1.0, 1.25]}
    )
    r = LOOP_RADIUS
    left.add_patch(plt.Circle((0.0, r), r, fill=False, ec=C.light, lw=6))
    colors = (C.red, C.orange, C.aqua, C.blue)
    for ratio, color in zip(LOOP_HEIGHTS, colors):
        outcome, end = loop_end(ratio)
        angle = np.linspace(0.0, end, 300)
        if outcome == "loops":
            angle = np.linspace(0.0, 2.0 * np.pi, 400)
        else:
            left.plot(r * np.sin(angle), r - r * np.cos(angle), color=color, lw=2.5)
            x, y = flight_after_leaving(ratio)
            left.plot(x, r + y, "--", color=color)
            left.plot(x[0], r + y[0], "o", color=color, ms=7)
        right.plot(
            np.degrees(angle),
            loop_force(angle, ratio),
            color=color,
            label=f"from {ratio:g} R",
        )
    right.axhline(0.0, color=C.gray, lw=1)
    left.set(
        xlabel="$x$ (m)",
        ylabel="height (m)",
        title="Too low: off the track before the top",
        xlim=(-0.6, 0.6),
        ylim=(-0.08, 1.12),
        aspect="equal",
    )
    right.set(
        xlabel="angle from the bottom of the loop (degrees)",
        ylabel="push of the track / weight",
        title="The track can push, not pull",
        xlim=(0.0, 360.0),
        ylim=(-0.4, 7.4),
        xticks=np.arange(0, 361, 60),
    )
    right.legend(loc="upper center", ncol=2, fontsize=11, title="released")
    fig.tight_layout()
    return fig


def plot_rod():
    """Acceleration along the rod at release, and the pin force as it swings down."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.5))
    x = np.linspace(0.0, ROD_LENGTH, 100)
    alpha = falling_rod(0.0)[1]
    left.plot(x, alpha * x / GRAVITY, color=C.blue)
    left.axhline(1.0, color=C.gray, lw=1.5, ls="--")
    equal = 2.0 * ROD_LENGTH / 3.0
    left.fill_between(
        x, 1.0, alpha * x / GRAVITY, where=x >= equal, color=C.red, alpha=0.15, lw=0
    )
    left.plot(equal, 1.0, "o", color=C.red, ms=7)
    left.text(0.05, 1.05, "a coin in free fall", color=C.gray)
    left.text(0.55, 0.55, "the rod", color=C.blue)
    left.text(1.17, 1.02, "coins left\nbehind", color=C.red, ha="right", va="bottom")
    left.set(
        xlabel="distance from the pivot (m)",
        ylabel=r"downward acceleration / $g$",
        title="At release, the tip falls faster than $g$",
        xlim=(0.0, ROD_LENGTH),
        ylim=(0.0, 1.6),
    )
    angle = np.linspace(0.0, 90.0, 181)
    _, _, along, across = falling_rod(angle)
    weight = ROD_MASS * GRAVITY
    right.plot(angle, np.hypot(along, across) / weight, color=C.blue)
    right.axhline(1.0, color=C.gray, lw=1.5, ls="--")
    right.text(88.0, 1.05, "rod at rest", color=C.gray, ha="right")
    right.set(
        xlabel="angle turned (degrees)",
        ylabel="force in the pivot / weight",
        title="The pivot feels a quarter, then 2.5 times",
        xlim=(0.0, 90.0),
        ylim=(0.0, 2.7),
        xticks=np.arange(0, 91, 15),
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for name, kappa in SHAPES.items():
        a, friction = slope_motion(25.0, kappa)
        print(
            f"{name}: a = {a:.3f} m/s^2 on 25 deg, needs mu >= "
            f"{friction / np.cos(np.radians(25.0)):.3f}, slips beyond {slip_angle(kappa):.1f} deg"
        )
    start = rolling_start()
    v, _ = bowling_ball(start)
    distance = BOWL_SPEED * start - 0.5 * BOWL_FRICTION * GRAVITY * start**2
    print(f"bowling ball rolls after {start:.2f} s and {distance:.1f} m at {v:.2f} m/s")
    for ratio in LOOP_HEIGHTS:
        outcome, angle = loop_end(ratio)
        print(f"release at {ratio:g} R: {outcome}, {np.degrees(angle):.1f} deg")
    for angle in (0.0, 90.0):
        omega, alpha, along, across = falling_rod(angle)
        print(
            f"rod at {angle:g} deg: omega = {omega:.2f} rad/s, alpha = {alpha:.2f} rad/s^2, "
            f"pin {np.hypot(along, across):.2f} N"
        )
    finish_figures(
        {
            "rolling_wheel.png": plot_wheel(),
            "rolling_friction.png": plot_friction(),
            "loop.png": plot_loop(),
            "falling_rod.png": plot_rod(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
