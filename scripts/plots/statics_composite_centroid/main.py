"""Centroids of composite areas from a parts table, checked against the polygon formula.

Panel (a) is a T-section made of a flange and a web; the script computes its
centroid and its second moment of area about the centroidal axis with the
parallel-axis theorem. Panel (b) is a plate made of a rectangle and a
semicircular end, with a circular hole and a triangular corner cut-out
treated as negative areas. Each composite result is checked against the
centroid of the exact boundary, a polygon with finely divided arcs, computed
with the shoelace (Green's theorem) formulas. Two more examples find the
centroid of a parabolic area from strips and the angle at which a bus tips.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle, Wedge

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# T-section (mm): flange on top of a web, origin at the bottom of the web.
FLANGE = (120.0, 20.0)  # width, thickness
WEB = (20.0, 80.0)  # width, height
# Plate (mm): rectangle with a semicircular right end, a hole and a corner notch.
PLATE = (200.0, 120.0)  # width, height of the rectangular part
HOLE_DIAMETER = 40.0  # centred on the semicircle's centre
NOTCH_LEG = 60.0  # legs of the right-triangle cut from the lower-left corner
ARC_POINTS = 4000  # vertices per arc in the polygon check
SPANDREL = (4.0, 3.0)  # width b and height h of the area under y = h (x/b)^2
BUS_TRACK = 2.1  # m between the wheels of one axle (illustrative)
BUS_BODY = (10.0, 1.2)  # mass (t) and height of the centre of mass (m)
LOWER_DECK_HEIGHT = 1.3  # m, centre of mass of a passenger on the lower deck
UPPER_DECK_HEIGHT = 3.0  # m, the same on the upper deck
PASSENGER = 0.07  # t


def composite_centroid(parts):
    """Return (A, x_bar, y_bar) from (area, x_c, y_c) rows; holes have negative area."""
    table = np.asarray([p[:3] for p in parts], dtype=float)
    area = table[:, 0].sum()
    return area, table[:, 0] @ table[:, 1] / area, table[:, 0] @ table[:, 2] / area


def polygon_centroid(vertices):
    """Area and centroid of a simple polygon (counter-clockwise) by the shoelace formulas."""
    x, y = np.asarray(vertices, dtype=float).T
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cross = x * yn - xn * y
    area = 0.5 * cross.sum()
    return (
        area,
        ((x + xn) * cross).sum() / (6 * area),
        ((y + yn) * cross).sum() / (6 * area),
    )


def t_section_parts(flange=FLANGE, web=WEB):
    """Rows (area, x_c, y_c, I_c, label) of the T-section, x measured from the web axis."""
    (bf, tf), (bw, hw) = flange, web
    return [
        (bw * hw, 0.0, hw / 2, bw * hw**3 / 12, "1 web"),
        (bf * tf, 0.0, hw + tf / 2, bf * tf**3 / 12, "2 flange"),
    ]


def second_moment(parts, y_bar):
    """I about the horizontal centroidal axis: sum of I_c + A d^2 (parallel-axis theorem)."""
    return sum(i_c + a * (y_c - y_bar) ** 2 for a, _, y_c, i_c, _ in parts)


def plate_parts(plate=PLATE, hole=HOLE_DIAMETER, notch=NOTCH_LEG):
    """Rows (area, x_c, y_c, label) of the plate; the hole and the notch are negative."""
    width, height = plate
    r = height / 2
    return [
        (width * height, width / 2, height / 2, "1 rectangle"),
        (np.pi * r**2 / 2, width + 4 * r / (3 * np.pi), height / 2, "2 semicircle"),
        (-np.pi * hole**2 / 4, width, height / 2, "3 hole"),
        (-(notch**2) / 2, notch / 3, notch / 3, "4 notch"),
    ]


def plate_boundary(plate=PLATE, hole=HOLE_DIAMETER, notch=NOTCH_LEG, n=ARC_POINTS):
    """Outer boundary (counter-clockwise) and hole boundary of the plate as polygons."""
    width, height = plate
    r = height / 2
    arc = np.linspace(-np.pi / 2, np.pi / 2, n)
    outer = np.vstack(
        [
            [[notch, 0.0]],
            np.column_stack([width + r * np.cos(arc), r + r * np.sin(arc)]),
            [[0.0, height], [0.0, notch]],
        ]
    )
    circle = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    inner = np.column_stack(
        [width + hole / 2 * np.cos(circle), r + hole / 2 * np.sin(circle)]
    )
    return outer, inner


def plate_centroid_exact():
    """Centroid of the plate from its boundary polygons (outer minus hole)."""
    outer, inner = plate_boundary()
    a1, x1, y1 = polygon_centroid(outer)
    a2, x2, y2 = polygon_centroid(inner)
    area = a1 - a2
    return area, (a1 * x1 - a2 * x2) / area, (a1 * y1 - a2 * y2) / area


def spandrel_strips(n, size=SPANDREL):
    """Area and centroid under y = h (x/b)^2 from n vertical strips.

    Each strip is a rectangle with the height of the curve at its middle.
    """
    b, h = size
    dx = b / n
    x = (np.arange(n) + 0.5) * dx
    y = h * (x / b) ** 2
    return composite_centroid(np.column_stack([y * dx, x, y / 2]))


def bus_centre(lower=0, upper=0):
    """Total mass (t) and height of the centre of mass (m) of a loaded bus."""
    mass = np.array([BUS_BODY[0], lower * PASSENGER, upper * PASSENGER])
    height = np.array([BUS_BODY[1], LOWER_DECK_HEIGHT, UPPER_DECK_HEIGHT])
    return mass.sum(), mass @ height / mass.sum()


def tipping_angle(height, track=BUS_TRACK):
    """Slope (deg) at which the weight passes over the lower wheels of a rigid body."""
    return np.degrees(np.arctan(track / (2 * height)))


def mark(ax, x, y, main=False):
    """A dot for the centroid of a part, a large cross for the whole."""
    if main:
        ax.plot(x, y, "P", ms=14, color=C.red, mec="white", zorder=7)
    else:
        ax.plot(x, y, "o", ms=6, color=C.ink, zorder=6)


def make_figure():
    """Draw the T-section and the plate with part and composite centroids."""
    fig, (ax_t, ax_p) = plt.subplots(1, 2, figsize=(11.5, 4.7), width_ratios=[1, 1.65])
    parts = t_section_parts()
    y_bar = composite_centroid(parts)[2]
    (bf, tf), (bw, hw) = FLANGE, WEB
    ax_t.add_patch(Rectangle((-bw / 2, 0), bw, hw, fc="#bcd8f6", ec=C.gray))
    ax_t.add_patch(Rectangle((-bf / 2, hw), bf, tf, fc="#fbd0b8", ec=C.gray))
    for area, x_c, y_c, _, _ in parts:
        mark(ax_t, x_c, y_c)
        ax_t.text(x_c + 14, y_c, f"{area:.0f} mm²", va="center")
    ax_t.axhline(y_bar, color=C.red, ls="--", lw=1.3)
    mark(ax_t, 0, y_bar, True)
    ax_t.text(16, y_bar - 9, f"{y_bar:.0f} mm", color=C.red)
    ax_t.set(xlim=(-bf / 2 - 8, bf / 2 + 8), ylim=(-6, hw + tf + 8))
    ax_t.set_title("Closer to the heavier part")

    width, height = PLATE
    r = height / 2
    ax_p.add_patch(Rectangle((0, 0), width, height, fc="#bcd8f6", ec=C.gray))
    ax_p.add_patch(Wedge((width, r), r, -90, 90, fc="#fbd0b8", ec=C.gray))
    hole = Circle((width, r), HOLE_DIAMETER / 2, fc="white", ec=C.gray, hatch="//")
    corner = [[0, 0], [NOTCH_LEG, 0], [0, NOTCH_LEG]]
    notch = Polygon(corner, closed=True, fc="white", ec=C.gray, hatch="//")
    for patch in (hole, notch):
        patch.set_zorder(3)
        ax_p.add_patch(patch)
    box = {"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85}
    shifts = (
        (-6, 14, "right"),
        (-2, 32, "center"),
        (0, -36, "center"),
        (32, -9, "left"),
    )
    for (area, x_c, y_c, _), (dx, dy, ha) in zip(plate_parts(), shifts, strict=True):
        mark(ax_p, x_c, y_c)
        text = f"{area:+.0f} mm²".replace("-", "−")
        ax_p.text(x_c + dx, y_c + dy, text, ha=ha, bbox=box, zorder=5)
    _, x_bar, y_bar = composite_centroid(plate_parts())
    mark(ax_p, x_bar, y_bar, True)
    ax_p.text(
        x_bar + 2,
        y_bar + 11,
        f"({x_bar:.1f}, {y_bar:.1f})",
        color=C.red,
        bbox=box,
        zorder=5,
    )
    ax_p.set(xlim=(-8, width + r + 8), ylim=(-6, height + 6))
    ax_p.set_title("Holes count as negative areas")
    for ax in (ax_t, ax_p):
        ax.set(aspect="equal", xlabel="x [mm]", ylabel="y [mm]")
        ax.grid(False)
    fig.tight_layout()
    return fig


def plot_strips():
    """Four strips under a parabola, and the error of the centroid against their number."""
    b, h = SPANDREL
    fig, (ax, err) = plt.subplots(1, 2, figsize=(11, 4.3))
    x = np.linspace(0, b, 200)
    ax.plot(x, h * (x / b) ** 2, color=C.ink)
    for xc in (0.5, 1.5, 2.5, 3.5):
        y = h * (xc / b) ** 2
        ax.add_patch(Rectangle((xc - 0.5, 0), 1, y, fc="#bcd8f6", ec=C.blue))
        mark(ax, xc, y / 2)
    _, xs, ys = spandrel_strips(4)
    mark(ax, 0.75 * b, 0.3 * h, True)
    ax.text(0.1, 2.55, f"four strips: ({xs:.2f}, {ys:.2f}) m", color=C.blue)
    ax.text(0.1, 2.2, "exact: (3.00, 0.90) m", color=C.red)
    ax.set(xlabel="x [m]", ylabel="y [m]", xlim=(0, 4.05), ylim=(0, 3.05))
    ax.set_title("Weigh the strips, average their centres")
    n = 2 ** np.arange(1, 9)
    data = np.array([spandrel_strips(k)[1:] for k in n])
    for k, (exact, color, name) in enumerate(
        ((0.75 * b, C.blue, "horizontal"), (0.3 * h, C.orange, "vertical"))
    ):
        rel = 100 * np.abs(data[:, k] / exact - 1)
        err.loglog(n, rel, "o-", color=color, label=f"{name} position")
    err.set(
        xlabel="number of strips",
        ylabel="error of the centroid [%]",
        title="Twice the strips, a quarter of the error",
        xticks=n,
    )
    err.xaxis.set_major_formatter("{x:.0f}")
    err.xaxis.set_minor_formatter("")
    err.legend()
    fig.tight_layout()
    return fig


def plot_bus():
    """A bus on the slope at which it tips, and that slope against its load."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11, 4.8), width_ratios=[1, 1.15])
    _, height = bus_centre(upper=40)
    angle = tipping_angle(height)
    t = -np.radians(angle)  # leans towards the right wheel
    turn = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    half = BUS_TRACK / 2

    def place(points):
        return (np.asarray(points, dtype=float) - [half, 0]) @ turn.T

    outline = [[-1.25, 0.35], [1.25, 0.35], [1.25, 4.2], [-1.25, 4.2]]
    ax.add_patch(Polygon(place(outline), fc="#fbe3e3", ec=C.gray, lw=1.5))
    ax.plot(*place([[-1.25, 2.1], [1.25, 2.1]]).T, color=C.gray, lw=2)
    for x in (-half, half):
        corners = [[x - 0.14, 0], [x + 0.14, 0], [x + 0.14, 0.75], [x - 0.14, 0.75]]
        ax.add_patch(Polygon(place(corners), fc=C.gray))
    ax.plot(*place([[-2.6, 0], [2.1, 0]]).T, color=C.gray, lw=2)
    for y, name in ((BUS_BODY[1], "empty"), (height, "40 upstairs")):
        p = place([[0, y]])[0]
        color = C.blue if name == "empty" else C.red
        ax.plot(*p, "o", color=color, ms=8, zorder=5)
        ax.plot([p[0]] * 2, [p[1], -1.2], "--", color=color, lw=1.6)
    ax.text(0.1, -1.0, "40 upstairs:\non the wheel", color=C.red, va="center")
    ax.text(-0.45, -1.0, "empty:\nstill inside", color=C.blue, ha="right", va="center")
    ax.set(xlim=(-3.4, 3.1), ylim=(-1.4, 4.9), aspect="equal")
    ax.set_title(f"On a slope of {angle:.0f}°")
    ax.axis("off")
    people = np.arange(0, 61)
    cases = (((0, 1), C.red, "all upstairs"), ((1, 0), C.blue, "all downstairs"))
    for (low, up), color, name in cases:
        slope = [tipping_angle(bus_centre(low * n, up * n)[1]) for n in people]
        curve.plot(people, slope, color=color, label=name)
    curve.plot(40, angle, "o", color=C.ink, zorder=5)
    curve.set(
        xlabel="number of passengers",
        ylabel="slope at which the bus tips [deg]",
        title="Where they sit matters more than how many",
        xlim=(0, 60),
        ylim=(25, 45),
    )
    curve.legend(loc="lower left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    parts = t_section_parts()
    area, _, y_bar = composite_centroid(parts)
    print(
        f"T-section: A = {area:.0f} mm^2, y_bar = {y_bar:.2f} mm, "
        f"I_x = {second_moment(parts, y_bar):.0f} mm^4"
    )

    print(f"{'part':<14}{'A (mm^2)':>12}{'x_c (mm)':>11}{'y_c (mm)':>11}")
    for a, x_c, y_c, label in plate_parts():
        print(f"{label:<14}{a:12.1f}{x_c:11.2f}{y_c:11.2f}")
    area_p, x_bar, y_bar_p = composite_centroid(plate_parts())
    exact = plate_centroid_exact()
    print(
        f"plate, parts table: A = {area_p:.1f} mm^2, centroid ({x_bar:.3f}, {y_bar_p:.3f}) mm"
    )
    print(
        f"plate, boundary polygon: A = {exact[0]:.1f} mm^2, "
        f"centroid ({exact[1]:.3f}, {exact[2]:.3f}) mm"
    )
    a, x, y = spandrel_strips(4)
    print(f"spandrel, 4 strips: A = {a:.4f} m^2, centroid ({x:.3f}, {y:.3f}) m")
    for upper in (0, 40):
        mass, height = bus_centre(upper=upper)
        print(
            f"bus, {upper} upstairs: {mass:.1f} t at {height:.3f} m, "
            f"tips at {tipping_angle(height):.1f} deg"
        )
    figures = {
        "bus_tilt.png": plot_bus(),
        "strip_centroid.png": plot_strips(),
        "statics_composite_centroid.png": make_figure(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
