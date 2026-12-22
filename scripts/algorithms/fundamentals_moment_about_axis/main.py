"""Compute the moment of a 3D force about a point and about an axis, and show which parts are invariant.

The force F = (100, -200, 50) N acts at P = (0.3, 0.4, 0.2) m. Its moment
about the origin is M_O = r x F, and its moment about the axis through O with
direction (2, 1, 2) is the projection M_a = u . (r x F), a scalar triple
product. Moving the reference point along the axis changes the first and not
the second. Two smaller examples show the moment arm of a spanner and the
difference between turning a steering wheel with one hand and with two.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.path import Path as MplPath

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

FORCE = np.array([100.0, -200.0, 50.0])  # N
POINT = np.array([0.3, 0.4, 0.2])  # point of application P (m)
AXIS_POINT = np.array([0.0, 0.0, 0.0])  # a point on the axis (m)
AXIS_DIRECTION = np.array([2.0, 1.0, 2.0])  # direction of the axis (any length)
SHIFTS = np.linspace(-1.0, 1.0, 81)  # shifts along the axis and line of action (m)
FORCE_SCALE = 1.0 / 600.0  # drawing length per unit force (m/N)
MOMENT_SCALE = 1.0 / 250.0  # drawing length per unit moment (m/(N m))
SPANNER_LENGTH = 0.30  # m, from the bolt to the hand
SPANNER_FORCE = 200.0  # N
WHEEL_RADIUS = 0.19  # m
HAND_FORCE = 50.0  # N, each hand


def unit(vector):
    """Return the unit vector along `vector`."""
    vector = np.asarray(vector, dtype=float)
    norm = np.linalg.norm(vector)
    if norm == 0.0:
        raise ValueError("zero vector has no direction")
    return vector / norm


def moment_about_point(about, point, force):
    """Moment (N m) about `about` of `force` (N) applied at `point` (m): r x F."""
    return np.cross(np.asarray(point) - np.asarray(about), force)


def moment_about_axis(axis_point, axis_direction, point, force):
    """Scalar moment about an axis: u . (r x F), r from any axis point to any point on F."""
    u = unit(axis_direction)
    r = np.asarray(point) - np.asarray(axis_point)
    return float(np.linalg.det(np.vstack((u, r, force))))


def split_moment(moment, axis_direction):
    """Split a moment vector into components parallel and perpendicular to an axis."""
    u = unit(axis_direction)
    parallel = np.dot(moment, u) * u
    return parallel, moment - parallel


def invariance_study(shifts=SHIFTS):
    """Moments as the reference point slides along the axis and F slides along its line.

    Returns |M_Q| for Q = A + s u, the axis moment for each Q, and the axis moment
    for each point of application P + s F/|F|.
    """
    u = unit(AXIS_DIRECTION)
    f_hat = unit(FORCE)
    point_moment = np.array(
        [
            np.linalg.norm(moment_about_point(AXIS_POINT + s * u, POINT, FORCE))
            for s in shifts
        ]
    )
    axis_moment_q = np.array(
        [moment_about_axis(AXIS_POINT + s * u, u, POINT, FORCE) for s in shifts]
    )
    axis_moment_p = np.array(
        [moment_about_axis(AXIS_POINT, u, POINT + s * f_hat, FORCE) for s in shifts]
    )
    return point_moment, axis_moment_q, axis_moment_p


def spanner_moment(angle_deg, force=SPANNER_FORCE, length=SPANNER_LENGTH):
    """Moment (N m) of a force at `angle_deg` to the handle: F times l sin(angle)."""
    return force * length * np.sin(np.radians(angle_deg))


def arrow(ax, start, end, color, lw=2.6, style="-|>"):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": style, "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def turn_arrow(ax, center, radius, start, end, color):
    """Curved arrow around a centre from angle `start` to `end` (deg)."""
    t = np.radians(np.linspace(start, end, 40))
    pts = np.column_stack((np.cos(t), np.sin(t))) * radius + center
    ax.add_patch(
        FancyArrowPatch(
            path=MplPath(pts), arrowstyle="-|>", mutation_scale=16, lw=2.2, color=color
        )
    )


def plot_spanner():
    """The moment arm of a force at 60 degrees, and the moment at every angle."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11, 4.2), width_ratios=[1.2, 1])
    ax.plot([0, 0.32], [0, 0], color=C.light, lw=18, solid_capstyle="round", zorder=1)
    ax.add_patch(Circle((0, 0), 0.03, fc="white", ec=C.gray, lw=2, zorder=2))
    ax.plot(0, 0, "o", color=C.ink, ms=5, zorder=3)
    ax.text(-0.01, -0.052, "O", ha="center")
    hand = np.array([SPANNER_LENGTH, 0.0])
    t = np.radians(60.0)
    d = np.array([np.cos(t), np.sin(t)])
    arrow(ax, hand, hand + 0.19 * d, C.blue, 3)
    ax.text(0.405, 0.1, "200 N", color=C.blue)
    ax.plot(*np.array([hand - 0.32 * d, hand]).T, "--", color=C.blue, lw=1.2)
    foot = hand - np.dot(hand, d) * d
    ax.plot(*np.array([[0, 0], foot]).T, color=C.orange, lw=2.5)
    ax.text(0.04, -0.135, "arm\n0.26 m", color=C.orange, ha="center")
    ax.text(0.15, 0.045, "handle 0.30 m", color=C.gray, ha="center")
    ax.text(0.335, 0.018, r"$60^\circ$", color=C.gray, size=11)
    ax.set(xlim=(-0.08, 0.52), ylim=(-0.25, 0.2), aspect="equal")
    ax.set_title("The arm ends on the line of the force")
    ax.axis("off")

    angle = np.linspace(0, 180, 181)
    curve.plot(angle, spanner_moment(angle), color=C.orange)
    for a in (90, 60, 30):
        m = spanner_moment(a)
        curve.plot(a, m, "o", color=C.ink, ms=6)
        curve.text(a + 5, m + (3 if a == 90 else -5), f"{m:.0f} N·m")
    curve.set(
        xlabel="angle between force and handle [deg]",
        ylabel="moment on the bolt [N·m]",
        title="Pushing along the handle does nothing",
        xlim=(0, 180),
        ylim=(0, 70),
        xticks=[0, 30, 60, 90, 120, 150, 180],
    )
    fig.tight_layout()
    return fig


def plot_steering():
    """The same turning effect from two hands (a couple) and from one hand."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    r, scale = WHEEL_RADIUS, 0.0016  # drawing length per newton (m/N)
    cases = [
        ("Two hands: a pure couple", [(-r, -HAND_FORCE), (r, HAND_FORCE)]),
        ("One hand: the column is pushed too", [(r, 2 * HAND_FORCE)]),
    ]
    for ax, (title, hands) in zip(axes, cases, strict=True):
        ax.add_patch(Circle((0, 0), r, fc="none", ec=C.light, lw=11))
        ax.plot([-r, r], [0, 0], color=C.light, lw=7, zorder=0)
        ax.plot(0, 0, "o", color=C.ink, ms=7)
        for x, f in hands:
            arrow(ax, (x, 0), (x, scale * f), C.blue, 3)
            y = 0.075 if f > 0 else -0.085
            ax.text(
                x * 1.2,
                y,
                f"{abs(f):.0f} N",
                color=C.blue,
                ha="center" if x < 0 else "left",
            )
        push = sum(f for _, f in hands)
        moment = sum(x * f for x, f in hands)
        if push:
            arrow(ax, (0, 0), (0, -scale * push), C.red, 3)
            ax.text(0.015, -0.12, f"bearing\n{push:.0f} N", color=C.red)
        turn_arrow(ax, (0, 0), 0.07, 20, 160, C.orange)
        ax.text(0, 0.085, f"{moment:.0f} N·m", color=C.orange, ha="center")
        ax.set(xlim=(-0.3, 0.36), ylim=(-0.23, 0.23), aspect="equal")
        ax.set_title(title)
        ax.axis("off")
    fig.tight_layout()
    return fig


def make_figure():
    """The moment vector and its projection in 3D, and the invariance study."""
    u = unit(AXIS_DIRECTION)
    m_o = moment_about_point(AXIS_POINT, POINT, FORCE)
    parallel, _ = split_moment(m_o, u)

    fig = plt.figure(figsize=(11.5, 5.2))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    line = AXIS_POINT + np.array([-0.25, 0.55])[:, None] * u
    ax.plot(*line.T, "--", color=C.ink, lw=1.3)
    ax.text(*(line[-1] + [0, 0, 0.03]), "axis")
    vectors = [
        (AXIS_POINT, POINT, C.gray, r"$\mathbf{r}$", POINT * 0.5 + [0.05, 0, 0.03]),
        (POINT, FORCE * FORCE_SCALE, C.blue, r"$\mathbf{F}$", None),
        (AXIS_POINT, m_o * MOMENT_SCALE, C.orange, r"$\mathbf{M}_O$", None),
        (AXIS_POINT, parallel * MOMENT_SCALE, C.red, r"$M_a$", None),
    ]
    for start, vector, color, label, at in vectors:
        width = 4 if color == C.red else 2.5
        ax.quiver(*start, *vector, color=color, lw=width, arrow_length_ratio=0.14)
        at = start + 1.12 * vector if at is None else at
        if color == C.red:
            at = parallel * MOMENT_SCALE + [0.09, 0, 0.0]
        ax.text(*at, label, color=color, size=14)
    tip, foot = m_o * MOMENT_SCALE, parallel * MOMENT_SCALE
    ax.plot(*np.vstack((tip, foot)).T, ":", color=C.red, lw=1.5)
    ax.text(*(POINT + [0, 0, 0.04]), "P")
    ax.text(-0.02, 0.02, 0.04, "O", ha="right")
    ax.set(xlabel="x [m]", ylabel="y [m]", zlabel="z [m]")
    ax.set(xlim=(-0.2, 0.45), ylim=(-0.1, 0.45), zlim=(-0.45, 0.4))
    ax.set(xticks=[0, 0.3], yticks=[0, 0.4], zticks=[-0.4, 0, 0.4])
    ax.view_init(elev=20, azim=-120)
    ax.set_box_aspect((1, 1, 1), zoom=0.95)
    ax.set_title("Only the red part turns the axis")

    ax2 = fig.add_subplot(1, 2, 2)
    point_moment, axis_q, _ = invariance_study()
    ax2.plot(SHIFTS, point_moment, color=C.orange)
    ax2.plot(SHIFTS, axis_q, color=C.red)
    ax2.axhline(0.0, color=C.gray, lw=0.8)
    ax2.text(-0.4, 270, r"$|\mathbf{M}_Q|$ about a point on the axis", color=C.orange)
    ax2.text(-0.95, -55, r"$M_a = -25$ N·m about the axis itself", color=C.red)
    ax2.set(
        xlabel="position s of the point Q along the axis [m]",
        ylabel="moment [N·m]",
        ylim=(-80, 360),
        xticks=[-1, -0.5, 0, 0.5, 1],
        title="Move the point: one changes, one does not",
    )
    fig.tight_layout(w_pad=3)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    u = unit(AXIS_DIRECTION)
    m_o = moment_about_point(AXIS_POINT, POINT, FORCE)
    m_a = moment_about_axis(AXIS_POINT, u, POINT, FORCE)
    parallel, perpendicular = split_moment(m_o, u)
    print(
        f"M_O = ({m_o[0]:.1f}, {m_o[1]:.1f}, {m_o[2]:.1f}) N m, |M_O| = {np.linalg.norm(m_o):.1f} N m"
    )
    print(
        f"u = ({u[0]:.4f}, {u[1]:.4f}, {u[2]:.4f}), M_a = u . (r x F) = {m_a:.2f} N m"
    )
    print(
        f"parallel part {np.linalg.norm(parallel):.2f} N m, perpendicular part "
        f"{np.linalg.norm(perpendicular):.2f} N m"
    )
    point_moment, axis_q, axis_p = invariance_study()
    print(
        f"|M_Q| over the shifts: {point_moment.min():.1f} to {point_moment.max():.1f} N m; "
        f"M_a spread {np.ptp(np.concatenate((axis_q, axis_p))):.1e} N m"
    )
    print(
        "spanner: "
        + ", ".join(f"{spanner_moment(a):.1f} N m at {a} deg" for a in (90, 60, 30))
    )
    figures = {
        "spanner_moment.png": plot_spanner(),
        "fundamentals_moment_about_axis.png": make_figure(),
        "steering_couple.png": plot_steering(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
