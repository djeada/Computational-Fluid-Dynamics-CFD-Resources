"""Equilibrium of a particle held by cables: free-body diagram, force polygon and cable sag.

A 100 kg mass hangs from two cables at 30 and 45 degrees above the
horizontal. The tensions follow from the two scalar equilibrium equations,
solved as a linear system; the free-body diagram draws them to scale, and the
force polygon (weight and the two tensions placed head to tail) closes, which
is the graphical statement of sum F = 0. A cable loaded at midspan needs the
tension W/(2 sin theta), which grows without bound as it straightens; an
elastic wire settles where stretching supplies it. The same solver handles a
weight on three cables in space and finds the push at which one goes slack.
The last figure compares a hanging cable with a three-hinged arch.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # m/s^2
MASS = 100.0  # kg
ANGLE_RIGHT = np.radians(30.0)  # cable 1, above the horizontal, towards +x (rad)
ANGLE_LEFT = np.radians(45.0)  # cable 2, above the horizontal, towards -x (rad)
TRAFFIC_LIGHT_MASS = 20.0  # kg, for the sag example
TRAFFIC_LIGHT_ANGLE = np.radians(15.0)  # rad
HALF_SPAN = 5.0  # m, half the distance between the posts of the traffic light
WIRE_EA = 200e9 * 5e-6  # N, axial rigidity of a steel wire of 5 mm^2
HANGING_WEIGHT = 500.0  # N, on three cables in space
ANCHORS = ((3.0, 0.0, 4.0), (-2.0, 2.0, 5.0), (1.0, -3.0, 6.0))  # m, weight at origin
ARCH_SPAN = 40.0  # m
ARCH_RISE = 8.0  # m, also the sag of the cable
ARCH_LOAD = 20.0  # kN per metre of horizontal length


def concurrent_tensions(directions, load):
    """Solve sum_i T_i u_i + load = 0 for the tensions T_i of concurrent cables.

    ``directions`` holds one vector per cable pointing from the particle
    towards the anchor (normalised here); ``load`` is the applied force
    vector. The number of cables must equal the dimension (2 or 3).
    """
    u = np.asarray(directions, dtype=float)
    u = u / np.linalg.norm(u, axis=1, keepdims=True)
    return np.linalg.solve(u.T, -np.asarray(load, dtype=float))


def two_cable_closed_form(weight, theta1, theta2):
    """T1 = W cos(theta2)/sin(theta1 + theta2), T2 = W cos(theta1)/sin(theta1 + theta2)."""
    s = np.sin(theta1 + theta2)
    return weight * np.cos(theta2) / s, weight * np.cos(theta1) / s


def elastic_cable(load, half_span, ea, pretension=0.0):
    """Sag angle (rad) and tension (N) of a straight elastic wire loaded at midspan.

    The wire is straight before the load is applied, with tension `pretension`.
    Its halves stretch by 1/cos(theta) - 1, and theta follows from
    2 T sin(theta) = W. The half span cancels; it is kept to return the sag.
    """

    def surplus(theta):
        tension = pretension + ea * (1 / np.cos(theta) - 1)
        return 2 * tension * np.sin(theta) - load

    theta = brentq(surplus, 1e-12, np.radians(89.0), xtol=1e-14)
    tension = load / (2 * np.sin(theta))
    return theta, tension, half_span * np.tan(theta)


def slack_push(anchors, weight):
    """Horizontal push in +x (N) at which each cable of a 3D hanger goes slack.

    The tensions are linear in the push, so two solutions fix the line. An
    entry is infinite when that cable never goes slack for a positive push.
    """
    rest = concurrent_tensions(anchors, [0.0, 0.0, -weight])
    slope = concurrent_tensions(anchors, [1.0, 0.0, -weight]) - rest
    return np.where(slope < 0, -rest / np.where(slope < 0, slope, 1.0), np.inf)


def arch_moment(x, span=ARCH_SPAN, rise=ARCH_RISE, w=ARCH_LOAD, loaded=1.0):
    """Bending moment (kN m) in a three-hinged parabolic arch, sagging positive.

    The load w (kN/m of horizontal length) covers the left fraction `loaded`
    of the span, at least one half of it.
    """
    if not 0.5 <= loaded <= 1.0:
        raise ValueError("loaded must lie between 0.5 and 1")
    x = np.asarray(x, dtype=float)
    a = loaded * span
    left = w * a * (span - a / 2) / span
    beam = left * x - w * np.minimum(x, a) * (x - np.minimum(x, a) / 2)
    thrust = (left * span / 2 - w * span**2 / 8) / rise
    return beam - thrust * 4 * rise * x * (span - x) / span**2


def arrow(ax, start, vector, color, lw=2.6):
    """Draw an arrow from start along vector in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    end = np.asarray(start) + vector
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def make_figure(weight, t1, t2):
    """Free-body diagram and force polygon to scale, and tension against sag angle."""
    u1 = np.array([np.cos(ANGLE_RIGHT), np.sin(ANGLE_RIGHT)])
    u2 = np.array([-np.cos(ANGLE_LEFT), np.sin(ANGLE_LEFT)])
    w = np.array([0.0, -1.0])  # forces are drawn in units of the weight
    f1, f2 = t1 / weight * u1, t2 / weight * u2
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.3), width_ratios=[1.25, 0.9, 1.1])

    ax = axes[0]
    for u in (u1, u2):
        ax.plot(*np.array([[0, 0], 1.15 / u[1] * u]).T, color=C.gray, lw=1)
    ax.plot([-1.5, 2.1], [1.15, 1.15], color=C.gray, lw=4)
    ax.axhline(0, color=C.light, lw=1, ls="--")
    arrow(ax, (0, 0), f1, C.orange)
    arrow(ax, (0, 0), f2, C.orange)
    arrow(ax, (0, 0), w, C.blue)
    ax.plot(0, 0, "o", color=C.ink, ms=9, zorder=5)
    ax.text(0.72, 0.18, f"{t1:.0f} N", color=C.orange)
    ax.text(-0.75, 0.38, f"{t2:.0f} N", color=C.orange, ha="right")
    ax.text(0.08, -0.75, f"{weight:.0f} N", color=C.blue)
    ax.text(0.36, 0.04, r"$30^\circ$", size=11, color=C.gray)
    ax.text(-0.3, 0.04, r"$45^\circ$", size=11, color=C.gray, ha="right")
    ax.set(xlim=(-1.5, 2.1), ylim=(-1.15, 1.25), aspect="equal")
    ax.set_title("The forces on the hook")

    ax = axes[1]
    p1, p2 = w, w + f1
    ax.fill(*np.array([[0, 0], p1, p2]).T, color="#f3f3f3")
    arrow(ax, (0, 0), w, C.blue)
    arrow(ax, p1, f1, C.orange)
    arrow(ax, p2, f2, C.orange)
    ax.text(-0.06, -0.5, "weight", color=C.blue, ha="right", va="center")
    ax.text(0.36, -0.93, "right cable", color=C.orange)
    ax.text(0.36, -0.22, "left cable", color=C.orange)
    ax.set(xlim=(-0.5, 1.05), ylim=(-1.15, 0.15), aspect="equal")
    ax.set_title("Head to tail they close")
    for ax in axes[:2]:
        ax.axis("off")

    ax = axes[2]
    theta = np.linspace(1.0, 60.0, 400)
    ax.plot(theta, 1 / (2 * np.sin(np.radians(theta))), color=C.orange)
    for deg in (15, 5):
        ratio = 1 / (2 * np.sin(np.radians(deg)))
        ax.plot(deg, ratio, "o", color=C.ink, ms=6, zorder=5)
        ax.text(deg + 1.5, ratio + 0.3, f"{ratio:.1f} W at ${deg}^\\circ$")
    ax.axhline(0.5, color=C.gray, ls=":", lw=1.3)
    ax.text(59, 0.95, "vertical cables, W/2 each", color=C.gray, ha="right", size=10)
    ax.set(
        xlim=(0, 60),
        ylim=(0, 15),
        xlabel="slope of the cable [deg]",
        ylabel="cable tension / weight",
        title="A flat cable pulls hard",
    )
    fig.tight_layout()
    return fig


def plot_elastic_cable():
    """The tension that equilibrium demands and the one that stretching supplies."""
    load = TRAFFIC_LIGHT_MASS * GRAVITY
    theta, tension, _ = elastic_cable(load, HALF_SPAN, WIRE_EA)
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    deg = np.linspace(0.3, 8, 400)
    rad = np.radians(deg)
    ax.plot(
        deg,
        load / (2 * np.sin(rad)) / 1e3,
        color=C.orange,
        label="needed: W / (2 sin θ)",
    )
    ax.plot(
        deg,
        WIRE_EA * (1 / np.cos(rad) - 1) / 1e3,
        color=C.blue,
        label="supplied by the stretched wire",
    )
    ax.plot(np.degrees(theta), tension / 1e3, "o", color=C.ink, ms=8, zorder=5)
    ax.annotate(
        f"equilibrium: {np.degrees(theta):.1f}°, {tension:.0f} N",
        (np.degrees(theta), tension / 1e3),
        xytext=(3.9, 1.55),
    )
    ax.set(
        xlabel="slope of the wire θ [deg]",
        ylabel="tension [kN]",
        title="A real wire stretches until the two agree",
        xlim=(0, 8),
        ylim=(0, 7.2),
    )
    ax.legend(loc="upper center")
    fig.tight_layout()
    return fig


def plot_slack():
    """Three cables holding a weight, and their tensions while it is pushed sideways."""
    anchors = np.array(ANCHORS)
    fig = plt.figure(figsize=(11.5, 4.8))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    colors = (C.red, C.blue, C.aqua)
    for p, color, name in zip(anchors, colors, "ABC", strict=True):
        ax.plot(*np.array([[0, 0, 0], p]).T, color=color, lw=2)
        ax.plot([p[0]] * 2, [p[1]] * 2, [p[2], -1.5], color=C.light, lw=1, zorder=0)
        ax.scatter(*p, color=color, s=30)
        ax.text(*(p + [0, 0, 0.4]), name, color=color)
    ax.scatter(0, 0, 0, color=C.ink, s=60)
    ax.quiver(0, 0, 0, 0, 0, -1.6, color=C.blue, lw=2.5, arrow_length_ratio=0.25)
    ax.text(-0.2, 0, -1.5, "500 N", ha="right", color=C.blue)
    ax.quiver(0, 0, 0, 2.2, 0, 0, color=C.orange, lw=2.5, arrow_length_ratio=0.2)
    ax.text(1.4, 0, -1.0, "push", color=C.orange)
    ax.set(xlim=(-3, 4), ylim=(-4, 3), zlim=(-1.8, 6.5), xlabel="x [m]", ylabel="y [m]")
    ax.set(zlabel="z [m]", xticks=[-2, 0, 2, 4], yticks=[-3, 0, 2], zticks=[0, 3, 6])
    ax.view_init(elev=14, azim=-112)
    ax.set_box_aspect((1, 1, 1.05), zoom=0.95)
    ax.set_title("A weight on three cables")

    ax = fig.add_subplot(1, 2, 2)
    push = np.linspace(0, 200, 101)
    t = np.array([concurrent_tensions(anchors, [h, 0, -HANGING_WEIGHT]) for h in push])
    limit = slack_push(anchors, HANGING_WEIGHT).min()
    for k, (color, name) in enumerate(zip(colors, "ABC", strict=True)):
        ok = push <= limit
        ax.plot(push[ok], t[ok, k], color=color, label=f"cable {name}")
        ax.plot(push[~ok], t[~ok, k], ":", color=color, lw=1.5)
    ax.axhline(0, color=C.gray, lw=1)
    ax.axvspan(limit, 200, color=C.red, alpha=0.07)
    ax.text(limit + 4, 30, "formula wants\nA to push", color=C.red)
    ax.set(xlabel="horizontal push on the weight [N]", ylabel="tension [N]")
    ax.set(xlim=(0, 200), ylim=(-110, 500))
    ax.set_title(f"Cable A goes slack at {limit:.0f} N")
    ax.legend(loc="upper left")
    fig.tight_layout(w_pad=2)
    return fig


def plot_arch():
    """A cable and its mirror image, and the bending that a half-loaded arch suffers."""
    x = np.linspace(0, ARCH_SPAN, 401)
    y = 4 * ARCH_RISE * x * (ARCH_SPAN - x) / ARCH_SPAN**2
    fig, (ax, bend) = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax.plot(x, y, color=C.blue, lw=4)
    ax.plot(x, -y, color=C.orange, lw=2.5)
    for xi in np.linspace(0, ARCH_SPAN, 11):
        arrow(ax, (xi, 12.5), (0, -2.2), C.gray, 1.2)
    ax.plot([0, ARCH_SPAN], [12.5, 12.5], color=C.gray, lw=1.2)
    ax.text(20, 13, f"{ARCH_LOAD:.0f} kN per metre", ha="center", color=C.gray)
    ax.plot([0, 20, ARCH_SPAN], [0, ARCH_RISE, 0], "o", mfc="white", mec=C.ink, ms=8)
    ax.text(20, 4.4, "arch: compression only", color=C.blue, ha="center")
    ax.text(20, -5.8, "cable: tension only", color=C.orange, ha="center")
    ax.set(xlim=(-2, 42), ylim=(-9, 15), aspect="equal", xlabel="x [m]")
    ax.set_yticks([-8, 0, 8])
    ax.set_ylabel("height [m]")
    ax.set_title("An arch is a cable turned over")
    ax.grid(False)

    full, half = arch_moment(x), arch_moment(x, loaded=0.5)
    bend.plot(x, full, color=C.blue, label="load on the whole span")
    bend.plot(x, half, color=C.red, label="load on the left half only")
    bend.fill_between(x, 0, half, color=C.red, alpha=0.12)
    bend.set(
        xlabel="x [m]",
        ylabel="bending moment in the arch [kN·m]",
        title="Half the load bends it, all of it does not",
        xlim=(0, ARCH_SPAN),
        ylim=(-650, 800),
    )
    bend.legend(loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    weight = MASS * GRAVITY
    u1 = [np.cos(ANGLE_RIGHT), np.sin(ANGLE_RIGHT)]
    u2 = [-np.cos(ANGLE_LEFT), np.sin(ANGLE_LEFT)]
    t1, t2 = concurrent_tensions([u1, u2], [0.0, -weight])
    c1, c2 = two_cable_closed_form(weight, ANGLE_RIGHT, ANGLE_LEFT)
    print(f"2D: T1 = {t1:.1f} N, T2 = {t2:.1f} N (closed form {c1:.1f}, {c2:.1f} N)")

    tensions = concurrent_tensions(ANCHORS, [0.0, 0.0, -HANGING_WEIGHT])
    print("3D: T_A = {:.1f} N, T_B = {:.1f} N, T_C = {:.1f} N".format(*tensions))
    limit = slack_push(ANCHORS, HANGING_WEIGHT).min()
    print(f"3D: first cable slack at a push of {limit:.1f} N")
    theta, tension, sag = elastic_cable(
        TRAFFIC_LIGHT_MASS * GRAVITY, HALF_SPAN, WIRE_EA
    )
    print(
        f"elastic wire: {np.degrees(theta):.2f} deg, {tension:.0f} N, sag {sag:.3f} m"
    )
    x = np.linspace(0, ARCH_SPAN, 4001)
    print(
        f"arch: largest moment {np.abs(arch_moment(x)).max():.1e} kN m fully loaded, "
        f"{np.abs(arch_moment(x, loaded=0.5)).max():.0f} kN m half loaded"
    )
    figures = {
        "statics_cable_force_polygon.png": make_figure(weight, t1, t2),
        "elastic_cable.png": plot_elastic_cable(),
        "cable_slack.png": plot_slack(),
        "cable_and_arch.png": plot_arch(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
