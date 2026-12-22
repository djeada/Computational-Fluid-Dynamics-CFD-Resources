"""Buoyancy and stability: a block in a tank, and a barge that is tilted.

The first figure computes the weight of a block and the buoyant force on it, decides
whether it floats or sinks, and draws it at equilibrium. The second tilts a floating
barge at constant displacement, finds the new centre of buoyancy exactly, and plots
the righting arm against the angle of heel.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures, positive_float  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # gravitational acceleration (m/s^2)
DEFAULT_OBJECT_DENSITY = 500.0  # kg/m^3
DEFAULT_FLUID_DENSITY = 1000.0  # kg/m^3 (water)
DEFAULT_OBJECT_VOLUME = 1.0  # m^3

BARGE_BEAM = 6.0  # width of the barge (m)
BARGE_HEIGHT = 3.0  # keel to deck (m)
BARGE_DRAFT = 1.5  # keel to waterline when upright (m)
BARGE_KG = 2.0  # height of the centre of gravity above the keel (m)

TANK_WIDTH = 5.0  # drawing units, in sides of the block
WATER_DEPTH = 3.0
MAX_ARROW = 1.1  # length of the larger force arrow


def buoyancy_state(object_density, fluid_density, object_volume, g=G):
    """Return weight, buoyant force, floats flag and submerged volume fraction.

    The object floats if the buoyant force on the fully submerged object,
    rho_fluid V g, is at least its weight. A floating object sinks until the
    displaced volume gives a buoyant force equal to its weight, so its
    submerged fraction is rho_obj / rho_fluid.
    """
    weight = object_density * object_volume * g
    floats = fluid_density * object_volume * g >= weight
    submerged_fraction = object_density / fluid_density if floats else 1.0
    buoyant_force = fluid_density * submerged_fraction * object_volume * g
    return weight, buoyant_force, floats, submerged_fraction


def clip_below(polygon, level):
    """Part of a convex polygon (rows of x, y) with y below ``level``."""
    kept = []
    for (x0, y0), (x1, y1) in zip(polygon, np.roll(polygon, -1, axis=0)):
        if y0 <= level:
            kept.append((x0, y0))
        if (y0 <= level) != (y1 <= level):
            s = (level - y0) / (y1 - y0)
            kept.append((x0 + s * (x1 - x0), level))
    return np.array(kept).reshape(-1, 2)


def area_and_centroid(polygon):
    """Area and centroid of a polygon by the shoelace formula."""
    if len(polygon) < 3:
        return 0.0, np.zeros(2)
    nxt = np.roll(polygon, -1, axis=0)
    cross = polygon[:, 0] * nxt[:, 1] - nxt[:, 0] * polygon[:, 1]
    area = cross.sum() / 2
    if area == 0:
        return 0.0, np.zeros(2)
    return area, ((polygon + nxt) * cross[:, None]).sum(axis=0) / (6 * area)


def heeled_barge(
    angle, beam=BARGE_BEAM, height=BARGE_HEIGHT, draft=BARGE_DRAFT, kg=BARGE_KG
):
    """Barge cross-section turned clockwise by ``angle`` (rad), displacement kept.

    Returns a dict with the hull corners, centre of gravity G and centre of
    buoyancy B, all with the water surface at y = 0, and the righting arm GZ.
    """
    corners = np.array(
        [[-beam / 2, 0], [beam / 2, 0], [beam / 2, height], [-beam / 2, height]]
    )
    c, s = np.cos(angle), np.sin(angle)
    turn = np.array([[c, -s], [s, c]])  # row vectors times this turn clockwise
    hull, gravity = corners @ turn, np.array([0, kg]) @ turn

    def excess(level):
        return area_and_centroid(clip_below(hull, level))[0] - beam * draft

    level = brentq(excess, hull[:, 1].min(), hull[:, 1].max())
    _, buoyancy = area_and_centroid(clip_below(hull, level))
    down = np.array([0, level])
    return {
        "hull": hull - down,
        "G": gravity - down,
        "B": buoyancy - down,
        "GZ": buoyancy[0] - gravity[0],
    }


def metacentric_height(beam=BARGE_BEAM, draft=BARGE_DRAFT, kg=BARGE_KG):
    """GM = KB + BM - KG of a rectangular barge."""
    return draft / 2 + beam**2 / (12 * draft) - kg


def _arrow(ax, start, end, color):
    ax.annotate(
        "", end, start,
        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 2.5},
        annotation_clip=False,
    )  # fmt: skip


def plot_archimedes_principle(object_density, fluid_density, object_volume):
    """Draw the block in the tank with its two forces, starting at their centres."""
    weight, buoyant_force, floats, fraction = buoyancy_state(
        object_density, fluid_density, object_volume
    )
    fig, ax = plt.subplots(figsize=(8, 5.6))
    ax.fill_between([0, TANK_WIDTH], 0, WATER_DEPTH, color=BLUES(0.15), lw=0)
    ax.plot([0, TANK_WIDTH], [WATER_DEPTH] * 2, color=C.blue)
    bottom = WATER_DEPTH - fraction if floats else 1.0
    middle = TANK_WIDTH / 2
    ax.add_patch(
        plt.Rectangle((middle - 0.5, bottom), 1, 1, facecolor="#e9d8c8", ec=C.gray)
    )
    centre_g, centre_b = bottom + 0.5, bottom + fraction / 2
    scale = MAX_ARROW / max(weight, buoyant_force)
    for x, y, force, sign, color, name in (
        (middle - 0.15, centre_g, weight, -1, C.orange, "weight"),
        (middle + 0.15, centre_b, buoyant_force, 1, C.blue, "buoyancy"),
    ):
        _arrow(ax, (x, y), (x, y + sign * force * scale), color)
        ax.plot(x, y, "o", color=color)
        side = "right" if sign < 0 else "left"
        ax.text(
            middle + 0.62 * sign, y + sign * force * scale * 0.8,
            f"{name}\n{force:,.0f} N", color=color, ha=side, va="center",
        )  # fmt: skip
    title = (
        f"It floats with {fraction:.0%} of its volume under water"
        if floats
        else "It sinks: the weight exceeds the buoyancy"
    )
    ax.set(
        xlim=(0, TANK_WIDTH),
        ylim=(0 if not floats else 0.9, WATER_DEPTH + 1.2),
        aspect="equal",
        title=title,
    )
    ax.axis("off")
    return fig


def plot_stability(angle_deg=15.0):
    """The tilted barge beside its righting arm at every angle."""
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.25, 1]}
    )
    angle = np.radians(angle_deg)
    state = heeled_barge(angle)
    hull, g, b = state["hull"], state["G"], state["B"]
    left.fill_between([-4.8, 4.8], -3.2, 0, color=BLUES(0.12), lw=0)
    left.add_patch(plt.Polygon(hull, facecolor="#e9d8c8", edgecolor=C.gray, alpha=0.8))
    left.plot([-4.8, 4.8], [0, 0], color=C.blue)
    up = np.array([np.sin(angle), np.cos(angle)])  # the barge's own vertical
    metacentre = g + up * (b[0] - g[0]) / up[0]
    left.plot([b[0], b[0]], [b[1], metacentre[1]], ":", color=C.gray, lw=1.5)
    left.plot([g[0], metacentre[0]], [g[1], metacentre[1]], ":", color=C.gray, lw=1.5)
    _arrow(left, g, g - [0, 1.7], C.orange)
    _arrow(left, b, b + [0, 1.7], C.blue)
    for point, name, color, shift in (
        (g, "G", C.orange, (-0.35, 0.1)),
        (b, "B", C.blue, (0.2, -0.25)),
        (metacentre, "M", C.gray, (0.2, 0.1)),
    ):
        left.plot(*point, "o", color=color, zorder=5)
        left.text(point[0] + shift[0], point[1] + shift[1], name, color=color, size=14)
    left.set(xlim=(-4.8, 4.8), ylim=(-3.2, 3.2), aspect="equal")
    left.set_title(f"Heeled {angle_deg:.0f}°: the pair of forces turns it back")
    left.axis("off")

    degrees = np.linspace(0.01, 75, 200)
    cases = ((2.0, C.blue, "G 2.0 m above keel"), (2.9, C.red, "G 2.9 m above keel"))
    for kg, color, label in cases:
        arm = [heeled_barge(np.radians(d), kg=kg)["GZ"] for d in degrees]
        right.plot(degrees, arm, color=color, label=label)
    gm = metacentric_height()
    low = degrees < 32
    right.plot(
        degrees[low], gm * np.sin(np.radians(degrees[low])), "--", color=C.gray, lw=1.5,
        label=r"$GM\,\sin\varphi$",
    )  # fmt: skip
    right.axhline(0, color=C.gray, lw=1)
    right.set(
        xlabel=r"angle of heel $\varphi$ [°]",
        ylabel="righting arm GZ [m]",
        title="Positive: it rights itself",
        xlim=(0, 75),
    )
    right.legend(loc="lower left", fontsize=10)
    fig.tight_layout()
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument(
        "--object-density",
        type=positive_float,
        default=DEFAULT_OBJECT_DENSITY,
        help="object density in kg/m^3 (default: %(default)s)",
    )
    parser.add_argument(
        "--fluid-density",
        type=positive_float,
        default=DEFAULT_FLUID_DENSITY,
        help="fluid density in kg/m^3 (default: %(default)s)",
    )
    parser.add_argument(
        "--object-volume",
        type=positive_float,
        default=DEFAULT_OBJECT_VOLUME,
        help="object volume in m^3 (default: %(default)s)",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    use_note_style()
    figures = {
        "archimedes_principle.png": plot_archimedes_principle(
            args.object_density, args.fluid_density, args.object_volume
        ),
        "floating_stability.png": plot_stability(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
