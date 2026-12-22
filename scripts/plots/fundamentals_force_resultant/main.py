"""Reduce a coplanar force system on a plate to a force-couple system and a single resultant.

Three forces and a couple act on a 4 m x 2 m plate. The script sums the forces
into the resultant R, sums their moments about the corner O into M_O, and
finds the line of action of the single force that is equivalent to the whole
system (x R_y - y R_x = M_O). The three panels show the original loads, the
equivalent force-couple system at O, and the single resultant on its line of
action at perpendicular distance d = |M_O| / |R| from O. Two further examples
reduce four column loads on a slab and the water pressure on a gate, the
latter summed over faces as a CFD post-processor would do it.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.path import Path as MplPath

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

PLATE_WIDTH = 4.0  # m
PLATE_HEIGHT = 2.0  # m
# (magnitude N, direction in degrees counterclockwise from +x, point of application m)
FORCES = (
    (400.0, -90.0, (0.5, 2.0)),
    (300.0, -60.0, (2.5, 2.0)),
    (250.0, 180.0, (4.0, 0.5)),
)
COUPLE = 400.0  # applied couple moment (N m), counterclockwise positive
ORIGIN = np.array([0.0, 0.0])  # reduction point O (m)
ARROW_SCALE = 1.0 / 400.0  # drawing length per unit force (m/N)
SLAB_SIZE = (4.0, 3.0)  # length and width of the foundation slab (m)
SLAB_LOADS = ((20, 0, 0), (30, 4, 0), (10, 4, 3), (40, 0, 3))  # (kN down, x m, y m)
GATE_DEPTH = 3.0  # water depth in front of the gate (m)
GATE_WIDTH = 2.0  # m
RHO_G = 9.81  # specific weight of water (kN/m^3)


def force_vectors(forces=FORCES):
    """Return the force vectors (N) and their points of application (m) as arrays."""
    vectors = np.array(
        [
            magnitude * np.array([np.cos(np.radians(a)), np.sin(np.radians(a))])
            for magnitude, a, _ in forces
        ]
    )
    points = np.array([point for _, _, point in forces], dtype=float)
    return vectors, points


def moment_2d(point, force, about=ORIGIN):
    """Moment (N m, counterclockwise positive) of a force about a point: x F_y - y F_x."""
    rx, ry = np.asarray(point, dtype=float) - about
    return rx * force[1] - ry * force[0]


def resultant(vectors, points, couple=COUPLE, about=ORIGIN):
    """Return the resultant force R and the resultant moment M about `about`."""
    total = vectors.sum(axis=0)
    moment = couple + sum(moment_2d(p, f, about) for p, f in zip(points, vectors))
    return total, moment


def line_of_action(total, moment, about=ORIGIN):
    """Return a point on, and the unit direction of, the line where R alone acts.

    The point is the foot of the perpendicular from `about`, so its distance
    from `about` is the moment arm d = |M| / |R|.
    """
    magnitude = np.hypot(*total)
    if magnitude == 0.0:
        raise ValueError("a zero resultant reduces to a pure couple")
    direction = total / magnitude
    normal = np.array([direction[1], -direction[0]])  # unit vector with n x u = 1
    # A point a = s n satisfies a x R = s |R| (n x u) = s |R|, so s = M / |R|.
    return about + normal * moment / magnitude, direction


def axis_intercept(total, moment, y=0.0, about=ORIGIN):
    """Return x where the line of action crosses the horizontal line at height y."""
    if total[1] == 0.0:
        raise ValueError("a horizontal resultant never crosses a horizontal line")
    return about[0] + (moment + (y - about[1]) * total[0]) / total[1]


def slab_resultant(loads=SLAB_LOADS):
    """Resultant (kN) of parallel vertical loads and the point (x, y) where it acts."""
    f, x, y = np.asarray(loads, dtype=float).T
    total = f.sum()
    if total == 0.0:
        raise ValueError("a zero resultant reduces to a pure couple")
    return total, f @ x / total, f @ y / total


def base_pressure(x, total, eccentricity, size=SLAB_SIZE):
    """Linear soil pressure (kPa) under a rigid slab loaded off centre in x.

    q = N/A (1 + 12 e x / L^2) with x measured from the centre; valid while
    |e| <= L/6, beyond which the soil would have to pull.
    """
    length, width = size
    if abs(eccentricity) > length / 6:
        raise ValueError("load outside the middle third: the slab lifts off")
    return total / (length * width) * (1 + 12 * eccentricity * x / length**2)


def gate_faces(n, depth=GATE_DEPTH, width=GATE_WIDTH):
    """Force (kN) and height above the bottom (m) of n equal faces of a water gate.

    Each face carries the pressure at its centre times its area, which is what
    a CFD post-processor sums.
    """
    dz = depth / n
    z = (np.arange(n) + 0.5) * dz  # depth of the face centres below the surface
    return RHO_G * z * width * dz, depth - z


def arrow(ax, start, end, color, lw=2.6, scale=16):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": scale}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def draw_plate(ax):
    ax.add_patch(Rectangle((0, 0), PLATE_WIDTH, PLATE_HEIGHT, fc="#eeeeee", ec=C.gray))
    ax.plot(*ORIGIN, "o", color=C.ink, ms=6)
    ax.text(-0.2, -0.35, "O")


def draw_couple(ax, center, moment, color, radius=0.35):
    """Draw a curved arrow for a couple, counterclockwise when moment > 0."""
    theta = np.radians(np.linspace(200, -70, 40))
    if moment > 0:
        theta = theta[::-1]
    pts = np.column_stack((np.cos(theta), np.sin(theta))) * radius + center
    ax.add_patch(
        FancyArrowPatch(
            path=MplPath(pts), arrowstyle="-|>", mutation_scale=16, lw=2.2, color=color
        )
    )


def make_figure(vectors, points, total, moment):
    """The loads, the force-couple system at O, and the single resultant."""
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9), sharey=True)
    ax = axes[0]
    draw_plate(ax)
    labels = [(0.6, 2.75, "400 N"), (2.55, 2.5, "300 N"), (3.6, 0.72, "250 N")]
    for p, f, (x, y, text) in zip(points, vectors, labels, strict=True):
        arrow(ax, p - f * ARROW_SCALE, p, C.blue)
        ax.text(x, y, text, color=C.blue)
    draw_couple(ax, (2.0, 1.0), COUPLE, C.blue)
    ax.text(2.45, 1.05, "400 N·m", color=C.blue)
    ax.set_title("Three forces and a couple")

    ax = axes[1]
    draw_plate(ax)
    arrow(ax, ORIGIN - total * ARROW_SCALE, ORIGIN, C.orange, 3)
    draw_couple(ax, ORIGIN, moment, C.orange, radius=0.45)
    ax.text(0.45, 1.4, f"{np.hypot(*total):.0f} N", color=C.orange)
    ax.text(0.6, 0.2, f"{abs(moment):.0f} N·m clockwise", color=C.orange)
    ax.set_title("The same, seen from corner O")

    ax = axes[2]
    draw_plate(ax)
    foot, direction = line_of_action(total, moment)
    line = foot + np.array([-3.0, 1.0])[:, None] * direction
    ax.plot(*line.T, "--", color=C.orange, lw=1.3)
    start = np.array([axis_intercept(total, moment, y=2.0), 2.0])
    arrow(ax, start, start + total * ARROW_SCALE, C.orange, 3)
    ax.plot(*np.array([ORIGIN, foot]).T, color=C.gray, lw=1.5)
    ax.text(1.4, 1.2, f"{np.hypot(*total):.0f} N", color=C.orange)
    ax.text(1.05, -0.45, f"d = {np.hypot(*foot):.2f} m", color=C.gray)
    ax.set_title("One force, 0.94 m from O")

    for ax in axes:
        ax.set(xlim=(-0.8, 4.8), ylim=(-0.8, 3.2), aspect="equal", xlabel="x [m]")
        ax.grid(False)
    axes[0].set_ylabel("y [m]")
    fig.tight_layout()
    return fig


def plot_slab():
    """Column loads on a slab, their resultant, and the soil pressure it causes."""
    total, x_bar, y_bar = slab_resultant()
    length, width = SLAB_SIZE
    fig, (ax, soil) = plt.subplots(1, 2, figsize=(11, 4.4), width_ratios=[1, 1.1])
    ax.add_patch(Rectangle((0, 0), length, width, fc="#eeeeee", ec=C.gray))
    third = Rectangle((length / 3, 0), length / 3, width, fc="#d8e9fb", ec="none")
    ax.add_patch(third)
    ax.text(length / 2, 0.1, "middle third", color=C.gray, ha="center", size=10)
    for f, x, y in SLAB_LOADS:
        ax.plot(x, y, "o", ms=2.6 * np.sqrt(f), color=C.blue, clip_on=False)
        ha, dx = ("left", 0.25) if x == 0 else ("right", -0.25)
        ax.text(
            x + dx,
            y + (0.25 if y == 0 else -0.3),
            f"{f:.0f} kN",
            color=C.blue,
            ha=ha,
            va="center",
        )
    ax.plot(x_bar, y_bar, "o", ms=2.6 * np.sqrt(total) * 0.6, color=C.orange)
    ax.text(
        x_bar - 0.3, y_bar, f"{total:.0f} kN", color=C.orange, ha="right", va="center"
    )
    ax.plot(length / 2, width / 2, "+", color=C.ink, ms=12, mew=2)
    ax.text(length / 2 + 0.12, width / 2, "centre", va="center")
    ax.set(xlim=(-0.3, 4.3), ylim=(-0.3, 3.3), aspect="equal")
    ax.set(xlabel="x [m]", ylabel="y [m]", title="Four columns seen from above")
    ax.grid(False)

    x = np.linspace(-length / 2, length / 2, 50)
    q = base_pressure(x, total, x_bar - length / 2)
    soil.fill_between(x + length / 2, 0, q, color=C.orange, alpha=0.25)
    soil.plot(x + length / 2, q, color=C.orange, label="load 0.4 m off centre")
    mean = total / (length * width)
    soil.axhline(mean, ls="--", color=C.gray, lw=1.5, label="load at the centre")
    for k in (0, -1):
        soil.annotate(
            f"{q[k]:.1f} kPa",
            (x[k] + length / 2, q[k]),
            xytext=(8, 8) if k == 0 else (-2, 22),
            textcoords="offset points",
            ha="left" if k == 0 else "right",
            color=C.orange,
        )
    soil.set(xlabel="x [m]", ylabel="soil pressure [kPa]", ylim=(0, 18), xlim=(0, 4))
    soil.set_title("One end presses four times harder")
    soil.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_gate():
    """Water pressure on a gate summed over faces, and the error of the moment."""
    exact = RHO_G * GATE_WIDTH * GATE_DEPTH**2 / 2
    fig, (ax, err) = plt.subplots(1, 2, figsize=(11, 4.6))
    ax.add_patch(Rectangle((-3.4, 0), 3.4, GATE_DEPTH, fc="#dcebfb", ec="none"))
    ax.plot([0, 0], [0, GATE_DEPTH + 0.2], color=C.ink, lw=6, solid_capstyle="butt")
    ax.plot([-3.4, 3.4], [0, 0], color=C.gray, lw=2)
    force, height = gate_faces(6)
    for f, z in zip(force, height, strict=True):
        arrow(ax, (-f / 12, z), (0, z), C.blue, 2)
    ax.text(-3.3, 2.92, "six faces,\nthree metres of water", color=C.blue, va="top")
    arrow(ax, (0.06, 1.0), (0.06 + exact / 45, 1.0), C.orange, 3.5)
    ax.text(0.2, 1.12, f"{exact:.0f} kN at 1.0 m", color=C.orange)
    arrow(ax, (0.06, 1.5), (0.06 + exact / 45, 1.5), C.red, 1.8)
    ax.text(0.2, 1.62, "wrong: at half height", color=C.red)
    ax.set(xlim=(-3.4, 3.0), ylim=(-0.1, 3.4), xticks=[])
    ax.set_ylabel("height above the bottom [m]")
    ax.set_title("The resultant acts low on the gate")
    ax.grid(False)

    n = np.array([1, 2, 3, 6, 12, 24, 48, 96])
    moment = np.array([np.dot(*gate_faces(k)) for k in n])
    err.loglog(n, 100 * (moment / exact - 1), "o-", color=C.blue)
    err.axhline(50, color=C.red, ls="--")
    err.text(96, 65, "whole force at half height", color=C.red, ha="right")
    err.text(7, 2.2, "sum over the faces,\nerror $50/n^2$ percent", color=C.blue)
    err.set(
        xlabel="number of faces over the depth",
        ylabel="error of the moment about the bottom [%]",
        title="Six faces are good to 1.4%",
        ylim=(3e-3, 150),
        xticks=[1, 3, 6, 12, 24, 48, 96],
    )
    err.xaxis.set_major_formatter("{x:.0f}")
    err.xaxis.set_minor_formatter("")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    vectors, points = force_vectors()
    total, moment = resultant(vectors, points)
    foot, _ = line_of_action(total, moment)
    print(f"R = ({total[0]:.1f}, {total[1]:.1f}) N, |R| = {np.hypot(*total):.1f} N")
    print(f"direction {np.degrees(np.arctan2(total[1], total[0])):.1f} deg from +x")
    print(f"M_O = {moment:.1f} N m (counterclockwise positive)")
    print(f"moment arm d = |M_O|/|R| = {np.hypot(*foot):.3f} m")
    print(
        f"line of action crosses y = 0 at x = {axis_intercept(total, moment):.3f} m "
        f"and y = {PLATE_HEIGHT:.0f} m at x = "
        f"{axis_intercept(total, moment, y=PLATE_HEIGHT):.3f} m"
    )

    n_kn, x_bar, y_bar = slab_resultant()
    print(f"slab: {n_kn:.0f} kN at ({x_bar:.2f}, {y_bar:.2f}) m")
    for n in (3, 6):
        force, height = gate_faces(n)
        print(
            f"gate, {n} faces: {force.sum():.2f} kN, moment {force @ height:.2f} kN m"
        )
    figures = {
        "fundamentals_force_resultant.png": make_figure(vectors, points, total, moment),
        "slab_resultant.png": plot_slab(),
        "pressure_resultant.png": plot_gate(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
