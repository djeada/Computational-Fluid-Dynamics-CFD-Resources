"""Path, polar and rotating-frame descriptions of the acceleration of a particle.

Five motions are drawn. Two cars that brake from different speeds show speed
against distance. A road curve entered directly from a straight and through a
clothoid shows the jump of the normal acceleration v^2 / rho. A projectile
(30 m/s at 50 degrees, no drag) shows the normal-tangential components of
gravity and the osculating circle. A bead on a frictionless rod rotating at
3 rad/s (r = r0 cosh(w t)) has no radial acceleration at all, only the
transverse term 2 r' theta'. A puck sliding in a straight line over a turntable
is seen from the rotating frame, where the Coriolis and centrifugal
accelerations bend its path.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # g (m/s^2)
LAUNCH_SPEED = 30.0  # v0 (m/s)
LAUNCH_ANGLE = np.radians(50.0)  # theta0 (rad)
ROD_RATE = 3.0  # constant rod angular velocity theta' (rad/s)
BEAD_START = 0.1  # r0 (m)
BEAD_DURATION = 0.75  # length of the bead path (s)
TABLE_RATE = 0.6  # turntable angular velocity Omega (rad/s), counterclockwise
PUCK_START = np.array([-1.0, -0.3])  # inertial start of the puck (m)
PUCK_VELOCITY = np.array([0.8, 0.0])  # constant inertial puck velocity (m/s)
PUCK_DURATION = 2.5  # (s)
CAR_SPEEDS = (50.0 / 3.6, 60.0 / 3.6)  # (m/s)
REACTION_TIME = 1.0  # typical for an alert driver (s)
BRAKING = 8.0  # deceleration of a good car on a dry road (m/s^2)
ROAD_SPEED = 80.0 / 3.6  # (m/s)
ROAD_RADIUS = 300.0  # (m)
TRANSITION = 70.0  # length of the clothoid (m)


def projectile_state(t, v0=LAUNCH_SPEED, angle=LAUNCH_ANGLE, g=GRAVITY):
    """Position, velocity and acceleration (each shape (2, n)) of a drag-free projectile."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    vx, vy = v0 * np.cos(angle), v0 * np.sin(angle)
    r = np.array([vx * t, vy * t - 0.5 * g * t**2])
    v = np.array([np.full_like(t, vx), vy - g * t])
    a = np.array([np.zeros_like(t), np.full_like(t, -g)])
    return r, v, a


def normal_tangential(v, a):
    """Speed, tangential and normal acceleration, unit vectors and radius of curvature.

    Where the path is straight the normal is not defined by the motion; the left
    normal is returned there, with an infinite radius. The speed must not vanish.
    """
    speed = np.hypot(v[0], v[1])
    if np.any(speed == 0.0):
        raise ValueError("a particle at rest has no direction of motion")
    e_t = v / speed
    a_t = np.sum(a * e_t, axis=0)
    left = np.array([-e_t[1], e_t[0]])
    a_left = np.sum(a * left, axis=0)
    a_n = np.abs(a_left)
    e_n = np.where(a_left < 0.0, -left, left)
    rho = np.divide(speed**2, a_n, out=np.full_like(speed, np.inf), where=a_n > 0.0)
    return speed, a_t, a_n, e_t, e_n, rho


def braking_speed(x, v0, reaction=REACTION_TIME, decel=BRAKING):
    """Speed (m/s) at distance x from where the danger is seen; 0 after stopping."""
    braked = np.maximum(np.asarray(x, dtype=float) - v0 * reaction, 0.0)
    return np.sqrt(np.maximum(v0**2 - 2.0 * decel * braked, 0.0))


def stopping_distance(v0, reaction=REACTION_TIME, decel=BRAKING):
    """Reaction distance plus braking distance (m)."""
    return v0 * reaction + v0**2 / (2.0 * decel)


def road_curvature(s, transition, radius=ROAD_RADIUS):
    """Curvature (1/m) of a road, straight for s < 0, that turns into a circle.

    With transition > 0 the curvature rises linearly over that length (a clothoid);
    with transition = 0 the circle begins at once.
    """
    s = np.asarray(s, dtype=float)
    if transition == 0.0:
        return np.where(s < 0.0, 0.0, 1.0 / radius)
    return np.clip(s / transition, 0.0, 1.0) / radius


def bead_state(t, r0=BEAD_START, w=ROD_RATE):
    """Polar coordinates and their rates of the bead on a frictionless rotating rod."""
    t = np.asarray(t, dtype=float)
    r = r0 * np.cosh(w * t)
    r_dot = r0 * w * np.sinh(w * t)
    r_ddot = r0 * w**2 * np.cosh(w * t)
    theta = w * t
    return r, r_dot, r_ddot, theta, np.full_like(t, w), np.zeros_like(t)


def polar_acceleration(r, r_dot, r_ddot, theta_dot, theta_ddot):
    """Radial and transverse acceleration components a_r, a_theta."""
    return r_ddot - r * theta_dot**2, r * theta_ddot + 2.0 * r_dot * theta_dot


def puck_in_rotating_frame(t, start=PUCK_START, velocity=PUCK_VELOCITY, w=TABLE_RATE):
    """Position (2, n) of a puck moving uniformly in the inertial frame, seen from a
    frame that rotates counterclockwise at w about the origin."""
    t = np.asarray(t, dtype=float)
    inertial = start[:, None] + velocity[:, None] * t
    c, s = np.cos(w * t), np.sin(w * t)
    return np.array(
        [c * inertial[0] + s * inertial[1], -s * inertial[0] + c * inertial[1]]
    )


def rotating_frame_accelerations(r_rel, v_rel, w=TABLE_RATE):
    """Coriolis -2 Omega x v_rel and centrifugal -Omega x (Omega x r_rel) in the plane."""
    coriolis = -2.0 * w * np.array([-v_rel[1], v_rel[0]])
    centrifugal = w**2 * r_rel
    return coriolis, centrifugal


def rotating_frame_check(n=4001):
    """Max difference between the finite-difference relative acceleration and the
    sum of the Coriolis and centrifugal terms (the inertial acceleration is zero)."""
    t = np.linspace(0.0, PUCK_DURATION, n)
    r = puck_in_rotating_frame(t)
    dt = t[1] - t[0]
    v = np.gradient(r, dt, axis=1)
    a = np.gradient(v, dt, axis=1)
    coriolis, centrifugal = rotating_frame_accelerations(r, v)
    interior = slice(5, -5)
    return np.max(np.abs(a[:, interior] - (coriolis + centrifugal)[:, interior]))


def arrow(ax, origin, vector, color, label=None, width=0.006):
    ax.quiver(
        origin[0],
        origin[1],
        vector[0],
        vector[1],
        angles="xy",
        scale_units="xy",
        scale=1.0,
        color=color,
        width=width,
        label=label,
        zorder=3,
    )


def plot_stopping():
    """Speed against distance for two cars that see the same danger."""
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    stop = stopping_distance(CAR_SPEEDS[0])
    for v0, color in zip(CAR_SPEEDS, (C.blue, C.orange)):
        x = np.linspace(0.0, stopping_distance(v0), 400)
        ax.plot(x, 3.6 * braking_speed(x, v0), color=color)
        ax.text(1.0, 3.6 * v0 + 1.5, f"{3.6 * v0:.0f} km/h", color=color)
        ax.plot(v0 * REACTION_TIME, 3.6 * v0, "o", color=color, ms=6)
    hit = 3.6 * braking_speed(stop, CAR_SPEEDS[1])
    ax.axvline(stop, color=C.gray, lw=1, ls="--")
    ax.plot(stop, hit, "o", color=C.red, ms=8)
    ax.text(stop + 0.8, hit + 1.0, f"still {hit:.0f} km/h", color=C.red)
    ax.text(17.8, 61.0, "brakes begin to act", color=C.gray, fontsize=10)
    ax.set(
        xlabel="distance from where the danger is seen (m)",
        ylabel="speed (km/h)",
        title="Where the slower car has stopped, the faster one is still moving",
        xlim=(0.0, 37.0),
        ylim=(0.0, 68.0),
    )
    fig.tight_layout()
    return fig


def plot_road_curve():
    """A circle joined to a straight, directly and through a clothoid."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10.5, 4.4), gridspec_kw={"width_ratios": [1.0, 1.15]}
    )
    s = np.linspace(-60.0, 260.0, 3201)
    ds = s[1] - s[0]
    cases = (
        (0.0, C.red, "circle at once"),
        (TRANSITION, C.blue, f"{TRANSITION:.0f} m clothoid first"),
    )
    for transition, color, label in cases:
        curvature = road_curvature(s, transition)
        heading = np.cumsum(curvature) * ds
        x = s[0] + np.cumsum(np.cos(heading)) * ds
        y = np.cumsum(np.sin(heading)) * ds
        left.plot(x, y, color=color, label=label)
        right.plot(s, ROAD_SPEED**2 * curvature, color=color, label=label)
    left.set(
        xlabel="$x$ (m)",
        ylabel="$y$ (m)",
        title="The roads look much alike",
        xlim=(-60.0, 250.0),
        ylim=(-60.0, 150.0),
        aspect="equal",
    )
    left.legend(loc="upper left", fontsize=10)
    right.set(
        xlabel="distance along the road (m)",
        ylabel=r"normal acceleration $v^2/\rho$ (m/s$^2$)",
        title="The passengers feel the difference",
        ylim=(0.0, 2.0),
    )
    fig.tight_layout()
    return fig


def draw_projectile(ax):
    """Projectile with velocity, normal and tangential acceleration."""
    t_flight = 2.0 * LAUNCH_SPEED * np.sin(LAUNCH_ANGLE) / GRAVITY
    r, _, _ = projectile_state(np.linspace(0.0, t_flight, 400))
    ax.plot(r[0], r[1], color=C.ink, linewidth=1.5)
    r_m, v_m, a_m = projectile_state(np.array([0.12, 0.35, 0.5, 0.75]) * t_flight)
    _, a_t, a_n, e_t, e_n, rho = normal_tangential(v_m, a_m)
    scale_v, scale_a = 0.45, 1.2  # drawing scales (m per m/s, m per m/s^2)
    for k in range(r_m.shape[1]):
        arrows = (
            (scale_v * v_m[:, k], C.blue, "$v$"),
            (scale_a * a_t[k] * e_t[:, k], C.orange, "$a_t$"),
            (scale_a * a_n[k] * e_n[:, k], C.aqua, "$a_n$"),
        )
        for vector, color, label in arrows:
            arrow(ax, r_m[:, k], vector, color, label if k == 0 else None)
    centre = r_m[:, 0] + rho[0] * e_n[:, 0]
    phi = np.linspace(0.0, 2.0 * np.pi, 600)
    ax.plot(
        centre[0] + rho[0] * np.cos(phi),
        centre[1] + rho[0] * np.sin(phi),
        color=C.gray,
        linestyle=":",
        linewidth=1.3,
        label=rf"circle, $\rho$ = {rho[0]:.0f} m",
    )
    ax.set(
        xlim=(-5.0, 95.0),
        ylim=(-14.0, 48.0),
        aspect="equal",
        xlabel="$x$ (m)",
        ylabel="$y$ (m)",
        title="Thrown ball: along and across the path",
    )
    ax.legend(fontsize=10, loc="lower center", ncol=4, columnspacing=1.0)


def draw_bead(ax):
    """Bead on a rotating rod with the polar unit vectors and its acceleration."""
    r, _, _, theta, _, _ = bead_state(np.linspace(0.0, BEAD_DURATION, 300))
    ax.plot(r * np.cos(theta), r * np.sin(theta), color=C.ink, linewidth=1.5)
    r, r_dot, r_ddot, theta, w, alpha = bead_state(np.array([0.25, 0.45, 0.6, 0.72]))
    a_r, a_theta = polar_acceleration(r, r_dot, r_ddot, w, alpha)
    for k in range(len(r)):
        e_r = np.array([np.cos(theta[k]), np.sin(theta[k])])
        e_th = np.array([-np.sin(theta[k]), np.cos(theta[k])])
        p = r[k] * e_r
        ax.plot([0.0, p[0]], [0.0, p[1]], color=C.light, linewidth=1.5, zorder=0)
        first = k == 0
        acc = a_r[k] * e_r + a_theta[k] * e_th
        arrow(ax, p, 0.02 * acc, C.red, "$a$" if first else None, 0.012)
        arrow(ax, p, 0.07 * e_r, C.blue, "$e_r$" if first else None)
        arrow(ax, p, 0.07 * e_th, C.orange, r"$e_\theta$" if first else None)
    ax.plot(0.0, 0.0, "o", color=C.ink, ms=6)
    ax.set(
        xlim=(-0.5, 0.35),
        ylim=(-0.05, 0.5),
        aspect="equal",
        xlabel="$x$ (m)",
        ylabel="$y$ (m)",
        title="Bead on a turning rod: only sideways",
    )
    ax.legend(fontsize=11, loc="upper right")


def make_figure():
    """Draw the projectile and the bead with their accelerations."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(12.0, 4.8), gridspec_kw={"width_ratios": [1.08, 1.0]}
    )
    draw_projectile(left)
    draw_bead(right)
    fig.tight_layout()
    return fig


def plot_rotating_frame():
    """The same puck seen from the ground and from the turntable."""
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.2), sharey=True)
    t = np.linspace(0.0, PUCK_DURATION, 400)
    marks = np.linspace(0.3, 2.3, 5)
    inertial = PUCK_START[:, None] + PUCK_VELOCITY[:, None] * t
    dots = PUCK_START[:, None] + PUCK_VELOCITY[:, None] * marks
    for ax in axes:
        ax.add_patch(plt.Circle((0, 0), 1.2, color="0.94", zorder=0))
        ax.plot(0.0, 0.0, "+", color=C.gray, ms=10)
        ax.grid(False)
    axes[0].plot(*inertial, color=C.blue)
    axes[0].plot(*dots, "o", color=C.blue, ms=6)
    axes[0].annotate(
        "",
        xy=(0.55, 0.85),
        xytext=(0.95, 0.35),
        arrowprops={
            "arrowstyle": "->",
            "connectionstyle": "arc3,rad=0.25",
            "color": C.gray,
        },
    )
    axes[0].text(0.35, 0.55, f"{TABLE_RATE:g} rad/s", color=C.gray)
    r_m = puck_in_rotating_frame(marks)
    h = 1e-5
    forward, backward = (puck_in_rotating_frame(marks + d) for d in (h, -h))
    coriolis, centrifugal = rotating_frame_accelerations(
        r_m, (forward - backward) / (2.0 * h)
    )
    axes[1].plot(*puck_in_rotating_frame(t), color=C.blue)
    axes[1].plot(*r_m, "o", color=C.blue, ms=6)
    for k in range(len(marks)):
        for vectors, color, label in (
            (coriolis, C.violet, "Coriolis"),
            (centrifugal, C.orange, "centrifugal"),
        ):
            arrow(
                axes[1],
                r_m[:, k],
                0.45 * vectors[:, k],
                color,
                label if k == 0 else None,
            )
    axes[1].legend(loc="upper left", fontsize=11)
    for ax, title in zip(axes, ("From the ground: straight", "From the table: bent")):
        ax.set(
            xlim=(-1.3, 1.3),
            ylim=(-1.3, 1.3),
            aspect="equal",
            xlabel="$x$ (m)",
            title=title,
        )
    axes[0].set_ylabel("$y$ (m)")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    stop = stopping_distance(CAR_SPEEDS[0])
    print(
        f"stopping: {stop:.2f} m from 50 km/h, {stopping_distance(CAR_SPEEDS[1]):.2f} m "
        f"from 60 km/h, which still moves at "
        f"{3.6 * braking_speed(stop, CAR_SPEEDS[1]):.1f} km/h after {stop:.2f} m"
    )
    a_road = ROAD_SPEED**2 / ROAD_RADIUS
    print(
        f"road curve: v^2/R = {a_road:.3f} m/s^2, "
        f"jerk on the clothoid = {a_road * ROAD_SPEED / TRANSITION:.3f} m/s^3"
    )
    t_flight = 2.0 * LAUNCH_SPEED * np.sin(LAUNCH_ANGLE) / GRAVITY
    _, v, a = projectile_state([0.0, 0.5 * t_flight])
    _, _, a_n, _, _, rho = normal_tangential(v, a)
    print(f"projectile: rho at launch = {rho[0]:.1f} m, at apex = {rho[1]:.1f} m")
    r, r_dot, r_ddot, _, w, alpha = bead_state(np.array([0.5]))
    a_r, a_theta = polar_acceleration(r, r_dot, r_ddot, w, alpha)
    print(
        f"bead at t = 0.5 s: r = {r[0]:.4f} m, a_r = {a_r[0]:.2e}, a_theta = {a_theta[0]:.4f} m/s^2"
    )
    print(
        f"rotating frame: max |a_rel - (Coriolis + centrifugal)| = {rotating_frame_check():.2e} m/s^2"
    )

    finish_figures(
        {
            "dynamics_path_coordinates.png": make_figure(),
            "stopping_distance.png": plot_stopping(),
            "road_curve.png": plot_road_curve(),
            "rotating_frame.png": plot_rotating_frame(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
