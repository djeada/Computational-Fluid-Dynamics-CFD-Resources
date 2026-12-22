"""Support reactions of a planar rigid body and the rank test for proper constraint.

Every support contributes reaction components: a roller one force along its
normal, a pin two forces, a fixed support two forces and a couple. Each
component is a column [d_x, d_y, x d_y - y d_x] (or [0, 0, 1] for a couple) of
a 3 x r matrix; the body is properly constrained when this matrix has rank 3,
statically determinate when in addition r = 3, and indeterminate to degree
r - 3 when r > 3. The script solves the reactions of a simply supported beam
with a point load and a partial uniform load, and classifies six support
layouts, including two improper ones (parallel and concurrent reactions). It
then shows what the reactions tell: when a mobile crane tips, how large they
grow close to an improper layout, how a settling prop reloads a cantilever,
and how a moment changes while a vehicle crosses a beam.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

BEAM_LENGTH = 6.0  # m
POINT_LOAD = 10.0e3  # N, downward at x = 2 m
POINT_LOAD_X = 2.0  # m
UDL = 5.0e3  # N/m, downward on 3 m <= x <= 6 m
UDL_START, UDL_END = 3.0, 6.0  # m
CRANE_WEIGHT = 300.0  # kN, crane without its load
CRANE_BASE = 5.0  # m between rear and front outriggers
CRANE_ARM = 2.5  # m from the front outriggers back to the crane's centre of gravity
CRANE_LOAD = 100.0  # kN
PROP_SPAN = 6.0  # m
PROP_LOAD = 10.0  # kN/m
PROP_EI = 12e3  # kN m^2, about that of a 270 mm deep rolled steel I-section
INFLUENCE_SPAN = 10.0  # m
INFLUENCE_SECTION = 4.0  # m from the left support
AXLES = ((100.0, 0.0), (50.0, -4.0))  # (kN, m behind the front axle)


def reaction_components(supports):
    """Expand supports into reaction components (kind, point, direction).

    ``supports`` is a list of (type, (x, y), normal) with type "pin",
    "roller" or "fixed"; ``normal`` is the direction of a roller's reaction.
    """
    components = []
    for kind, point, normal in supports:
        if kind not in ("pin", "roller", "fixed"):
            raise ValueError(f"unknown support type: {kind!r}")
        if kind in ("pin", "fixed"):
            components += [("force", point, (1.0, 0.0)), ("force", point, (0.0, 1.0))]
        if kind == "fixed":
            components.append(("couple", point, None))
        if kind == "roller":
            components.append(
                ("force", point, tuple(np.asarray(normal) / np.linalg.norm(normal)))
            )
    return components


def reaction_matrix(supports):
    """3 x r matrix: force components and moment about the origin of unit reactions."""
    columns = []
    for kind, (x, y), d in reaction_components(supports):
        if kind == "couple":
            columns.append([0.0, 0.0, 1.0])
        else:
            columns.append([d[0], d[1], x * d[1] - y * d[0]])
    return np.array(columns).T


def classify_supports(supports):
    """Return (r, rank, label) with label 'determinate', 'indeterminate (n)' or 'improper'."""
    matrix = reaction_matrix(supports)
    r = matrix.shape[1]
    rank = np.linalg.matrix_rank(matrix)
    if rank < 3:
        label = "improper (partial constraint)" if r < 3 else "improper"
    elif r == 3:
        label = "determinate"
    else:
        label = f"indeterminate, degree {r - 3}"
    return r, rank, label


def load_resultant(forces, couples=()):
    """Sum of applied point forces ((x, y), (F_x, F_y)) and couples as [F_x, F_y, M_O]."""
    total = np.zeros(3)
    for (x, y), (fx, fy) in forces:
        total += [fx, fy, x * fy - y * fx]
    total[2] += sum(couples)
    return total


def solve_reactions(supports, forces, couples=()):
    """Reaction components for a determinate body: A R + resultant = 0."""
    r, rank, label = classify_supports(supports)
    if label != "determinate":
        raise ValueError(f"reactions are not determined by statics: {label}")
    return np.linalg.solve(reaction_matrix(supports), -load_resultant(forces, couples))


def example_beam():
    """Pin at A (x = 0), roller at B (x = 6 m), point load and partial uniform load."""
    supports = [("pin", (0.0, 0.0), None), ("roller", (BEAM_LENGTH, 0.0), (0.0, 1.0))]
    resultant = UDL * (UDL_END - UDL_START)
    forces = [
        ((POINT_LOAD_X, 0.0), (0.0, -POINT_LOAD)),
        ((0.5 * (UDL_START + UDL_END), 0.0), (0.0, -resultant)),
    ]
    return supports, forces


LAYOUTS = [
    ("Pin + roller", [("pin", (0, 0), None), ("roller", (6, 0), (0, 1))]),
    ("Fixed end (cantilever)", [("fixed", (0, 0), None)]),
    (
        "Pin + two rollers",
        [("pin", (0, 0), None), ("roller", (3, 0), (0, 1)), ("roller", (6, 0), (0, 1))],
    ),
    (
        "Three parallel rollers",
        [
            ("roller", (0, 0), (0, 1)),
            ("roller", (3, 0), (0, 1)),
            ("roller", (6, 0), (0, 1)),
        ],
    ),
    (
        "Pin + roller whose reaction\npasses through the pin",
        [("pin", (0, 0), None), ("roller", (6, 0), (-1, 0))],
    ),
    ("Pin only", [("pin", (0, 0), None)]),
]


def draw_support(ax, kind, point, normal, size=0.35):
    """Draw a pin (triangle), roller (triangle on circles, oriented) or fixed wall (hatch)."""
    x, y = point
    if kind == "fixed":
        ax.fill(
            [x - 0.25, x, x, x - 0.25],
            [-0.8, -0.8, 0.8, 0.8],
            color=C.light,
            hatch="///",
            edgecolor=C.gray,
        )
        return
    n = np.array([0.0, 1.0]) if normal is None else np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    t = np.array([-n[1], n[0]])
    p = np.array(point, float)
    base = p - 1.4 * size * n
    tri = np.array([p, base + size * t, base - size * t])
    ax.fill(*tri.T, color=C.gray, zorder=2)
    if kind == "roller":
        for s in (-0.5, 0.5):
            c = base + s * size * t - 0.18 * n
            ax.add_patch(plt.Circle(c, 0.15, color=C.gray, zorder=2))


def draw_reactions(ax, supports, color=C.orange):
    """Draw unit reaction components as arrows (couples as curved arrows)."""
    normals = {tuple(point): normal for _, point, normal in supports}
    for kind, (x, y), d in reaction_components(supports):
        if kind == "couple":
            ax.annotate(
                "",
                xy=(x + 0.55, y + 0.5),
                xytext=(x + 0.55, y - 0.5),
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": color,
                    "lw": 1.8,
                    "connectionstyle": "arc3,rad=0.9",
                },
            )
            continue
        d = np.asarray(d)
        n = normals[(x, y)]
        n = (
            np.array([0.0, 1.0])
            if n is None
            else np.asarray(n, float) / np.linalg.norm(n)
        )
        gap = 0.75 if abs(d @ n) > 0.9 else 0.05  # clear the support symbol
        head = np.array([x, y]) - gap * d
        ax.annotate(
            "",
            xy=head,
            xytext=head - 0.9 * d,
            arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.8},
        )


def crane_reactions(outreach, load=CRANE_LOAD):
    """Rear and front outrigger forces (kN) for a load ahead of the front outriggers."""
    rear = (CRANE_WEIGHT * CRANE_ARM - load * outreach) / CRANE_BASE
    return rear, CRANE_WEIGHT + load - rear


def tipping_load(outreach):
    """Load (kN) at which the rear outriggers lift off."""
    return CRANE_WEIGHT * CRANE_ARM / np.asarray(outreach, dtype=float)


def inclined_link_reactions(angle_deg, load=10.0, span=6.0):
    """Pin at A and a link at B inclined at `angle_deg` to the beam axis.

    The load (kN) acts downward at midspan. Returns (A_x, A_y, link force) in
    kN, the link pushing up and to the left.
    """
    a = np.radians(angle_deg)
    supports = [
        ("pin", (0.0, 0.0), None),
        ("roller", (span, 0.0), (-np.cos(a), np.sin(a))),
    ]
    return solve_reactions(supports, [((span / 2, 0.0), (0.0, -load))])


def propped_cantilever(settlement=0.0, w=PROP_LOAD, span=PROP_SPAN, ei=PROP_EI):
    """Prop force (kN) and clamping moment (kN m, hogging) of a propped cantilever.

    The prop sinks by `settlement` (m). It cannot pull, so its force stops at zero.
    """
    prop = max(3 * w * span / 8 - 3 * ei * settlement / span**3, 0.0)
    return prop, w * span**2 / 2 - prop * span


def influence_moment(x, a=INFLUENCE_SECTION, span=INFLUENCE_SPAN):
    """Moment (kN m) at section a of a simple beam caused by a unit load at x."""
    x = np.asarray(x, dtype=float)
    value = np.where(x <= a, (span - a) * x / span, a * (span - x) / span)
    return np.where((x >= 0) & (x <= span), value, 0.0)


def vehicle_moment(front, axles=AXLES):
    """Moment (kN m) at the section with the front axle at `front` (m)."""
    front = np.asarray(front, dtype=float)
    return sum(p * influence_moment(front + offset) for p, offset in axles)


def arrow(ax, start, end, color, lw=2.6, scale=16):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": scale}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def make_figure():
    """Worked beam with computed reactions, then six support layouts with their class."""
    fig = plt.figure(figsize=(11.5, 7.6))
    grid = fig.add_gridspec(3, 3, height_ratios=[1.45, 1, 1], hspace=0.3, wspace=0.1)
    ax = fig.add_subplot(grid[0, :])
    supports, forces = example_beam()
    _, a_y, b_y = solve_reactions(supports, forces) / 1e3
    ax.plot([0, BEAM_LENGTH], [0, 0], color=C.ink, lw=7, solid_capstyle="butt")
    for kind, point, normal in supports:
        draw_support(ax, kind, point, normal)
    arrow(ax, (POINT_LOAD_X, 1.3), (POINT_LOAD_X, 0.1), C.blue)
    ax.text(POINT_LOAD_X - 0.1, 1.1, "10 kN", color=C.blue, ha="right")
    ax.plot([UDL_START, UDL_END], [0.75, 0.75], color=C.blue, lw=1.5)
    for x in np.linspace(UDL_START, UDL_END, 9):
        arrow(ax, (x, 0.75), (x, 0.1), C.blue, 1.2, 10)
    ax.text(4.5, 0.9, "5 kN/m", color=C.blue, ha="center")
    for x, value in ((0.0, a_y), (BEAM_LENGTH, b_y)):
        arrow(ax, (x, -0.8 - 0.075 * value), (x, -0.8), C.orange)
        ax.text(x + 0.12, -1.55, f"{value:.2f} kN", color=C.orange)
    ax.set(xlim=(-1.2, BEAM_LENGTH + 1.4), ylim=(-2.0, 1.45), aspect="equal")
    ax.axis("off")
    ax.set_title("Loads in blue, computed reactions in orange")

    for k, (title, layout) in enumerate(LAYOUTS):
        ax = fig.add_subplot(grid[1 + k // 3, k % 3])
        _, rank, label = classify_supports(layout)
        ax.plot([0, 6], [0, 0], color=C.ink, lw=5, solid_capstyle="butt")
        for kind, point, normal in layout:
            draw_support(ax, kind, point, normal)
        draw_reactions(ax, layout)
        color = C.gray if rank == 3 else C.red
        name = "Pin + roller aimed at the pin" if "passes" in title else title
        ax.text(3, -2.5, f"{label}", ha="center", color=color, size=11)
        ax.set_title(name, fontsize=12)
        ax.set(xlim=(-1.4, 7.6), ylim=(-2.7, 0.9), aspect="equal")
        ax.axis("off")
    return fig


def plot_crane():
    """A mobile crane as a rigid body, and its outrigger forces against outreach."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11.5, 4.7), width_ratios=[1.25, 1])
    a, k = 4.0, 0.0075  # outreach (m) and drawing length (m/kN)
    rear, front = crane_reactions(a)
    ax.plot([-6.5, 6], [0, 0], color=C.gray, lw=1.5)
    ax.add_patch(Rectangle((-5.6, 0.8), 6.0, 0.9, fc=C.light, ec=C.gray))
    ax.add_patch(Rectangle((-4.6, 1.7), 2.6, 1.1, fc=C.light, ec=C.gray))
    for x in (-CRANE_BASE, 0):
        ax.plot([x, x], [0.05, 0.8], color=C.gray, lw=5)
    ax.plot([-3.0, a], [2.4, 6.0], color=C.gray, lw=6, solid_capstyle="round")
    ax.plot([a, a], [6.0, 3.6], color=C.ink, lw=1.2)
    ax.add_patch(Rectangle((a - 0.45, 2.9), 0.9, 0.7, fc=C.blue))
    arrow(ax, (a, 2.9), (a, 2.9 - k * CRANE_LOAD), C.blue)
    arrow(ax, (-CRANE_ARM, 1.6), (-CRANE_ARM, 1.6 - k * CRANE_WEIGHT), C.blue)
    ax.text(a + 0.2, 2.2, "100 kN", color=C.blue)
    ax.text(-CRANE_ARM + 0.15, 0.25, "300 kN", color=C.blue)
    for x, f in ((-CRANE_BASE, rear), (0, front)):
        arrow(ax, (x, -k * f), (x, 0), C.orange)
        ax.text(x + 0.15, -0.75, f"{f:.0f} kN", color=C.orange)
    props = {"arrowstyle": "<->", "color": C.gray, "lw": 1}
    ax.annotate("", (0, 1.95), (a - 0.05, 1.95), arrowprops=props)
    ax.text(1.75, 2.05, "outreach 4 m", color=C.gray, ha="center")
    ax.set(xlim=(-6.6, 6.2), ylim=(-2.7, 6.4), aspect="equal")
    ax.set_title("A crane is a beam with an overhang")
    ax.axis("off")

    x = np.linspace(0, 9, 200)
    r, f = crane_reactions(x)
    limit = CRANE_WEIGHT * CRANE_ARM / CRANE_LOAD
    curve.plot(x[x <= limit], f[x <= limit], color=C.orange, label="front outriggers")
    curve.plot(x[x <= limit], r[x <= limit], color=C.blue, label="rear outriggers")
    curve.plot(x[x > limit], r[x > limit], ":", color=C.red)
    curve.axhline(0, color=C.gray, lw=1)
    curve.axvspan(limit, 9, color=C.red, alpha=0.08)
    curve.text(7.6, 130, "tips", color=C.red)
    curve.plot([a, a], [rear, front], "o", color=C.ink, ms=5, zorder=5)
    curve.set(
        xlabel="outreach of a 100 kN load [m]",
        ylabel="outrigger force [kN]",
        title=f"The rear lifts at {limit:.1f} m",
        xlim=(0, 9),
        ylim=(-40, 480),
    )
    curve.legend(loc="center left")
    fig.tight_layout()
    return fig


def plot_nearly_improper():
    """A link that points ever closer to the pin, and the force it then needs."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11, 4.0), width_ratios=[1.2, 1])
    ax.plot([0, 6], [0, 0], color=C.ink, lw=6, solid_capstyle="butt")
    draw_support(ax, "pin", (0, 0), None)
    for deg, color in ((90, C.aqua), (30, C.orange), (10, C.red)):
        t = np.radians(deg)
        end = np.array([6 + 1.7 * np.cos(t), -1.7 * np.sin(t)])
        ax.plot([6, end[0]], [0, end[1]], color=color, lw=4)
        ax.add_patch(Circle(end, 0.09, fc="white", ec=color, lw=1.5, zorder=4))
        ax.text(end[0] + 0.15, end[1] - 0.12, f"{deg}°", color=color)
    ax.add_patch(Circle((6, 0), 0.12, fc="white", ec=C.ink, lw=1.5, zorder=4))
    arrow(ax, (3, 1.3), (3, 0.08), C.blue)
    ax.text(3.12, 0.9, "10 kN", color=C.blue)
    ax.text(-0.15, 0.25, "A")
    ax.text(5.9, 0.25, "B")
    ax.set(xlim=(-0.7, 8.5), ylim=(-2.1, 1.6), aspect="equal")
    ax.set_title("Three positions of the link at B")
    ax.axis("off")
    deg = np.linspace(2, 90, 300)
    force = np.array([inclined_link_reactions(d)[2] for d in deg])
    curve.plot(deg, force, color=C.gray)
    for d, color in ((90, C.aqua), (30, C.orange), (10, C.red)):
        f = inclined_link_reactions(d)[2]
        curve.plot(d, f, "o", color=color, ms=8, zorder=5)
        curve.text(
            d + (2 if d < 90 else -2),
            f + 4,
            f"{f:.0f} kN",
            color=color,
            ha="left" if d < 90 else "right",
        )
    curve.set(
        xlabel="angle between link and beam [deg]",
        ylabel="force in the link [kN]",
        title="Improper is a limit, not a switch",
        xlim=(0, 92),
        ylim=(0, 120),
        xticks=[0, 10, 30, 60, 90],
    )
    fig.tight_layout()
    return fig


def plot_propped():
    """Compatibility at the prop, and the moments before and after it settles."""
    w, span, ei = PROP_LOAD, PROP_SPAN, PROP_EI
    x = np.linspace(0, span, 301)
    prop, _ = propped_cantilever()
    down = -w * x**2 * (6 * span**2 - 4 * span * x + x**2) / (24 * ei)
    up = prop * x**2 * (3 * span - x) / (6 * ei)
    fig, (ax, mom) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax.plot(x, 1e3 * down, color=C.blue, label="load alone, no prop")
    ax.plot(x, 1e3 * up, color=C.orange, label=f"prop alone, {prop:.1f} kN up")
    ax.plot(x, 1e3 * (down + up), color=C.ink, lw=3, label="sum: zero at the prop")
    ax.plot([span] * 2, 1e3 * np.array([down[-1], up[-1]]), "o", color=C.gray, ms=6)
    ax.set(
        xlabel="distance from the wall [m]",
        ylabel="deflection [mm]",
        title="The prop force closes the gap",
        ylim=(-165, 165),
    )
    ax.legend(loc="upper left")
    cases = [
        (0.0, C.blue, "-", "rigid prop"),
        (0.03, C.orange, "-", "prop sinks 30 mm"),
        (1.0, C.red, "--", "no prop"),
    ]
    for settlement, color, ls, name in cases:
        r, _ = propped_cantilever(settlement)
        moment = r * (span - x) - w * (span - x) ** 2 / 2
        mom.plot(x, moment, ls, color=color, label=name)
    mom.axhline(0, color=C.gray, lw=0.8)
    mom.set(
        xlabel="distance from the wall [m]",
        ylabel="bending moment [kN·m]",
        title="A sinking prop reloads the wall",
        ylim=(-190, 50),
    )
    mom.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_influence():
    """Influence line of a bending moment, and a two-axle vehicle crossing."""
    span = INFLUENCE_SPAN
    fig, (ax, run) = plt.subplots(1, 2, figsize=(11.5, 4.3))
    x = np.linspace(0, span, 501)
    line = influence_moment(x)
    ax.plot(x, line, color=C.blue)
    ax.fill_between(x, 0, line, color=C.blue, alpha=0.12)
    for p, xi, dx in ((100, 8.0, -0.7), (50, 4.0, 0.25)):
        h = float(influence_moment(xi))
        ax.plot([xi, xi], [0, h], color=C.orange, lw=2.5)
        ax.text(
            xi + dx,
            h + (0.4 if p == 100 else 0.08),
            f"{p} kN × {h:.1f} m",
            color=C.orange,
        )
    ax.set(
        xlabel="position of a unit load [m]",
        ylabel="moment at x = 4 m per kN of load [m]",
        title="Read off what each wheel contributes",
        xlim=(0, span),
        ylim=(0, 3),
    )
    front = np.linspace(0, span + 4, 1401)
    moment = vehicle_moment(front)
    best = front[np.argmax(moment)]
    run.plot(front, moment, color=C.blue)
    run.plot(best, moment.max(), "o", color=C.ink, zorder=5)
    run.text(best + 0.3, moment.max() + 4, f"{moment.max():.0f} kN·m, front axle on it")
    run.plot(8, float(vehicle_moment(8.0)), "o", color=C.orange, zorder=5)
    run.text(
        8.2, float(vehicle_moment(8.0)) + 5, "axles as on the left", color=C.orange
    )
    run.set(
        xlabel="position of the front axle [m]",
        ylabel="moment at x = 4 m [kN·m]",
        title="The worst place for the vehicle",
        xlim=(0, 14),
        ylim=(0, 290),
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    supports, forces = example_beam()
    reactions = solve_reactions(supports, forces)
    a_x, a_y, b_y = np.where(np.abs(reactions) < 1e-6, 0.0, reactions)  # drop -0.00
    print(
        f"beam reactions: A_x = {a_x / 1e3:.2f} kN, A_y = {a_y / 1e3:.2f} kN, "
        f"B_y = {b_y / 1e3:.2f} kN"
    )
    for title, layout in LAYOUTS:
        r, rank, label = classify_supports(layout)
        print(f"{title.replace(chr(10), ' '):<50} r = {r}, rank = {rank}: {label}")
    rear, front = crane_reactions(4.0)
    print(f"crane, 100 kN at 4 m: rear {rear:.0f} kN, front {front:.0f} kN")
    for deg in (90, 30, 10, 1):
        print(f"link at {deg} deg: {inclined_link_reactions(deg)[2]:.1f} kN")
    for settlement in (0.0, 0.01, 0.03):
        r, m = propped_cantilever(settlement)
        print(f"prop sinks {1e3 * settlement:.0f} mm: {r:.2f} kN, wall {m:.1f} kN m")
    print(
        f"vehicle: largest moment {vehicle_moment(np.linspace(0, 14, 1401)).max():.0f} kN m"
    )
    figures = {
        "statics_support_reactions.png": make_figure(),
        "crane_tipping.png": plot_crane(),
        "nearly_improper.png": plot_nearly_improper(),
        "propped_cantilever.png": plot_propped(),
        "influence_line.png": plot_influence(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
