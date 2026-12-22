"""Resolve forces along axes: a towed barge, a cable in space and a rotated frame.

The components of a force depend on the directions chosen for the axes; the
force itself does not. The script splits the pull of a towing rope into its
useful and its sideways part, writes the tension of a 3D cable as a vector,
expresses a 500 N force in a frame rotated by 30 degrees with the matrix whose
rows are the new unit vectors, and turns a book twice in two different orders
to show that rotations in space do not commute.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

FORCE = np.array([300.0, 400.0])  # components in the xy frame (N)
ANGLE = 30.0  # rotation of the x'y' frame relative to xy, counterclockwise (deg)
SWEEP = np.linspace(0.0, 360.0, 361)  # rotation angles for the sweep (deg)
AXIS_LENGTH = 560.0  # drawn length of the frame axes (N, same scale as FORCE)
ROPE_PULL = 500.0  # tension in the towing rope (N)
ROPE_ANGLE = 20.0  # angle between the rope and the canal (deg)
CABLE_A = np.array([1.0, 0.0, 3.0])  # upper end of the cable (m)
CABLE_B = np.array([5.0, 6.0, 0.0])  # ground anchor (m)
CABLE_TENSION = 500.0  # N


def rotation_matrix(theta_deg):
    """2D transformation matrix: rows are the new unit vectors e_x', e_y' in the old frame.

    Components transform as F' = Q F, and back as F = Q^T F.
    """
    t = np.radians(theta_deg)
    return np.array([[np.cos(t), np.sin(t)], [-np.sin(t), np.cos(t)]])


def rotation_matrix_z(theta_deg):
    """3D transformation matrix for a rotation of the frame by theta about the z axis."""
    q = np.eye(3)
    q[:2, :2] = rotation_matrix(theta_deg)
    return q


def rotation_matrix_x(theta_deg):
    """3D transformation matrix for a rotation of the frame by theta about the x axis."""
    q = np.eye(3)
    q[1:, 1:] = rotation_matrix(theta_deg)
    return q


def transform(vector, theta_deg):
    """Components of `vector` in a frame rotated by theta_deg."""
    return rotation_matrix(theta_deg) @ np.asarray(vector, dtype=float)


def force_along(start, end, magnitude):
    """Force vector of the given magnitude directed from `start` towards `end`."""
    r = np.asarray(end, dtype=float) - np.asarray(start, dtype=float)
    length = np.linalg.norm(r)
    if length == 0.0:
        raise ValueError("two distinct points are needed to define a direction")
    return magnitude * r / length


def direction_angles(vector):
    """Angles (deg) between a vector and the positive coordinate axes."""
    vector = np.asarray(vector, dtype=float)
    return np.degrees(np.arccos(vector / np.linalg.norm(vector)))


def arrow(ax, start, end, color, lw=2.5, style="-|>", ls="-"):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": style, "color": color, "lw": lw, "mutation_scale": 16}
    props |= {"shrinkA": 0, "shrinkB": 0, "linestyle": ls}
    ax.annotate("", xy=end, xytext=start, arrowprops=props)


def plot_barge():
    """The rope force to scale, and its two components against the rope angle."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11, 4.3), width_ratios=[1.25, 1])
    bow = np.array([0.0, 0.0])
    ax.axhspan(-2.2, 2.6, color="#eaf3fd", zorder=0)
    ax.axhspan(2.6, 3.4, color="#e9e2d3", zorder=0)
    hull = [[-6, -0.8], [-1.2, -0.8], [0, 0], [-1.2, 0.8], [-6, 0.8]]
    ax.add_patch(Polygon(hull, fc=C.light, ec=C.gray))
    t = np.radians(ROPE_ANGLE)
    u = np.array([np.cos(t), np.sin(t)])
    ax.plot(*np.array([bow, u * 2.9 / u[1]]).T, color=C.gray, lw=1.2)
    pull = 6.0 * u
    arrow(ax, bow, pull, C.blue, 3)
    arrow(ax, bow, (pull[0], 0), C.orange)
    arrow(ax, (pull[0], 0), pull, C.red)
    fx, fy = ROPE_PULL * u
    ax.text(1.4, 1.35, f"rope {ROPE_PULL:.0f} N", color=C.blue, ha="center")
    ax.text(2.8, -0.75, f"forward {fx:.0f} N", color=C.orange, ha="center")
    ax.text(5.85, 0.9, f"sideways\n{fy:.0f} N", color=C.red, va="center")
    ax.text(1.55, 0.13, r"$20^\circ$", color=C.gray)
    ax.text(-5.8, 2.85, "towpath", color=C.gray)
    ax.text(-5.8, 1.8, "canal", color=C.gray)
    ax.set(xlim=(-6.3, 8.4), ylim=(-2.2, 3.4), aspect="equal")
    ax.set_title("One pull does two jobs")
    ax.axis("off")

    angle = np.linspace(0, 90, 181)
    rad = np.radians(angle)
    curve.plot(angle, ROPE_PULL * np.cos(rad), color=C.orange, label="forward")
    curve.plot(angle, ROPE_PULL * np.sin(rad), color=C.red, label="sideways")
    curve.plot([ROPE_ANGLE] * 2, [fx, fy], "o", color=C.ink, zorder=5)
    curve.set(
        xlabel="angle between rope and canal [deg]",
        ylabel="component of the pull [N]",
        title="A small angle costs little pull",
        xlim=(0, 90),
        ylim=(0, 560),
        xticks=[0, 20, 45, 70, 90],
    )
    curve.legend(loc="lower center")
    fig.tight_layout()
    return fig


def plot_cable():
    """The cable in space with its three components as edges of a box."""
    force = force_along(CABLE_A, CABLE_B, CABLE_TENSION)
    fig = plt.figure(figsize=(7.4, 5.6))
    ax = fig.add_subplot(projection="3d")
    corner1 = CABLE_A + [CABLE_B[0] - CABLE_A[0], 0, 0]
    corner2 = corner1 + [0, CABLE_B[1] - CABLE_A[1], 0]
    path = np.array([CABLE_A, corner1, corner2, CABLE_B])
    labels = [
        (f"4 m ({force[0]:.0f} N)", (2, -0.3, -0.45), "left"),
        (f"6 m  ({force[1]:.0f} N)", (0, 0.6, 0.3), "center"),
        (f"$-$3 m\n($-${abs(force[2]):.0f} N)", (0, -0.15, 0.0), "right"),
    ]
    for k, (text, shift, ha) in enumerate(labels):
        ax.plot(*path[k : k + 2].T, color=C.orange, lw=2)
        ax.text(*(path[k : k + 2].mean(axis=0) + shift), text, color=C.orange, ha=ha)
    ax.plot([1, 1], [0, 0], [0, 3], color=C.gray, lw=5)
    ax.plot(*np.array([CABLE_A, CABLE_B]).T, color=C.blue, lw=1.2)
    tip = 0.62 * (CABLE_B - CABLE_A)
    ax.quiver(*CABLE_A, *tip, color=C.blue, lw=3, arrow_length_ratio=0.1)
    ax.text(*(CABLE_A + 0.4 * tip + [0, 0.1, 0.35]), "500 N", color=C.blue)
    ax.text(*(CABLE_A + [-0.5, 0, 0.15]), "A")
    ax.text(*(CABLE_B + [0.2, 0.1, -0.1]), "B")
    ground = [[(0, -0.5, 0), (6, -0.5, 0), (6, 6.5, 0), (0, 6.5, 0)]]
    ax.add_collection3d(Poly3DCollection(ground, fc="#f3f0e8", ec="none", alpha=0.6))
    ax.set(xlabel="x [m]", ylabel="y [m]", zlabel="z [m]")
    ax.set(xlim=(0, 6), ylim=(0, 6.5), zlim=(0, 3.4), xticks=range(0, 7, 2))
    ax.set_box_aspect((6, 6.5, 3.4), zoom=0.92)
    ax.view_init(elev=24, azim=-22)
    ax.set_zticks([0, 1, 2, 3])
    ax.set_title("Force components are in the ratio of the lengths")
    return fig


def make_figure():
    """The same force in two frames, and its components in every rotated frame."""
    q = rotation_matrix(ANGLE)
    f_new = q @ FORCE
    fig, (ax, sweep) = plt.subplots(1, 2, figsize=(11, 4.8))
    origin = np.zeros(2)
    axes = [((1.0, 0.0), "x", C.gray), ((0.0, 1.0), "y", C.gray)]
    axes += [(q[0], "x'", C.orange), (q[1], "y'", C.orange)]
    for direction, name, color in axes:
        tip = AXIS_LENGTH * np.asarray(direction)
        arrow(ax, origin, tip, color, 1.3, "->")
        ax.text(*(tip * 1.05), f"${name}$", color=color, ha="center", va="center")
    arrow(ax, origin, FORCE, C.blue, 3)
    ax.text(310, 425, "F = (300, 400) N", color=C.blue, ha="center")
    ax.plot([300, 300, 0], [0, 400, 400], ":", color=C.gray, lw=1.3)
    for k, (dx, dy, ha) in enumerate(((14, -48, "left"), (-12, -45, "right"))):
        foot = f_new[k] * q[k]
        ax.plot(*np.array([FORCE, foot]).T, "--", color=C.orange, lw=1.3)
        ax.plot(*foot, "o", color=C.orange, ms=5)
        ax.text(foot[0] + dx, foot[1] + dy, f"{f_new[k]:.0f} N", color=C.orange, ha=ha)
    ax.set(xlim=(-330, 640), ylim=(-50, 620), aspect="equal")
    ax.set_title(r"Two frames, $30^\circ$ apart, one force")
    ax.axis("off")

    comps = np.array([transform(FORCE, t) for t in SWEEP])
    sweep.plot(SWEEP, comps[:, 0], color=C.blue, label=r"$F_{x'}$")
    sweep.plot(SWEEP, comps[:, 1], color=C.orange, label=r"$F_{y'}$")
    size = np.linalg.norm(comps, axis=1)
    sweep.plot(SWEEP, size, "--", color=C.ink, lw=1.5, label=r"$|\mathbf{F}|$")
    sweep.plot([ANGLE] * 2, f_new, "o", color=C.ink, ms=5, zorder=5)
    sweep.set(
        xlim=(0, 360),
        ylim=(-560, 740),
        xticks=np.arange(0, 361, 60),
        xlabel=r"rotation of the frame $\theta$ [deg]",
        ylabel="component [N]",
        title="Components change, the length does not",
    )
    sweep.legend(loc="upper center", ncol=3)
    fig.tight_layout()
    return fig


def book_corners():
    """Corners of a book lying flat: width 2 (x), height 3 (y), thickness 0.5 (z)."""
    grid = np.array(np.meshgrid([-1, 1], [-1.5, 1.5], [-0.25, 0.25], indexing="ij"))
    return grid.reshape(3, -1)


def plot_rotation_order():
    """Turn a book by 90 degrees about the fixed x and z axes, in both orders."""
    turn_x, turn_z = rotation_matrix_x(90).T, rotation_matrix_z(90).T  # active turns
    rows = [
        ("first about x, then about z", [np.eye(3), turn_x, turn_z @ turn_x]),
        ("first about z, then about x", [np.eye(3), turn_z, turn_x @ turn_z]),
    ]
    faces = [(0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4)]
    faces.append((1, 3, 7, 5))  # the front cover, z = +0.25
    fig = plt.figure(figsize=(9.5, 7))
    for row, (name, turns) in enumerate(rows):
        for col, r in enumerate(turns):
            ax = fig.add_subplot(2, 3, 3 * row + col + 1, projection="3d")
            p = (r @ book_corners()).T
            polys = [p[list(f)] for f in faces]
            colors = ["#dfe8f3"] * 5 + [C.blue if row == 0 else C.orange]
            ax.add_collection3d(
                Poly3DCollection(polys, fc=colors, ec=C.ink, lw=0.8, alpha=0.95)
            )
            lim = (-1.6, 1.6)
            ax.set(xlim=lim, ylim=lim, zlim=lim, xticks=[], yticks=[], zticks=[])
            ax.set(xlabel="x", ylabel="y", zlabel="z")
            for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
                axis.labelpad = -12
            ax.set_box_aspect((1, 1, 1), zoom=1.1)
            ax.view_init(elev=24, azim=-55)
            ax.set_title(
                ["start", "one turn", "two turns"][col],
                loc="center",
                size=12,
                weight="normal",
            )
        y = 0.965 - 0.5 * row
        fig.text(0.02, y, name, weight="bold", color=C.blue if row == 0 else C.orange)
    fig.subplots_adjust(0.02, 0.02, 0.98, 0.9, 0.05, 0.28)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    t = np.radians(ROPE_ANGLE)
    print(
        f"barge: forward {ROPE_PULL * np.cos(t):.1f} N, "
        f"sideways {ROPE_PULL * np.sin(t):.1f} N"
    )
    cable = force_along(CABLE_A, CABLE_B, CABLE_TENSION)
    print(f"cable: T = {np.round(cable, 1)} N, angles {direction_angles(cable)} deg")
    q = rotation_matrix(ANGLE)
    f_new = q @ FORCE
    print(
        f"Q(30 deg) = [[{q[0, 0]:.4f}, {q[0, 1]:.4f}], [{q[1, 0]:.4f}, {q[1, 1]:.4f}]]"
    )
    print(
        f"F' = ({f_new[0]:.2f}, {f_new[1]:.2f}) N, |F'| = {np.linalg.norm(f_new):.2f} N"
    )
    print(f"Q^T F' = {q.T @ f_new} N (recovers F)")
    figures = {
        "barge_tow.png": plot_barge(),
        "cable_vector.png": plot_cable(),
        "fundamentals_coordinate_rotation.png": make_figure(),
        "rotation_order.png": plot_rotation_order(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
