"""Load, shear, moment and deflection diagrams of beams from a finite-element solver.

The beam is discretised with two-node Euler-Bernoulli (Hermite cubic) elements,
which handle statically determinate and indeterminate supports alike. The
support reactions come from the solved system; the shear force and bending
moment are then evaluated exactly from the applied loads and the reactions
with singularity functions (Macaulay brackets). Two cases are drawn: an
overhanging beam with a partial uniform load, a couple and an end load, and a
propped cantilever under a uniform load (one redundant reaction). Further figures
show the cut through a plank, a vehicle crossing a bridge, the stresses in a
T-section, the influence of the supports and the shear deflection.

Sign convention: loads positive downward, applied couples positive clockwise,
deflection v positive upward, V(x) = sum of upward forces left of the section,
M(x) positive when sagging, so that dV/dx = -w, dM/dx = V and EI v'' = M.
"""

import sys
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

KN = 1.0e3  # N per kN
E_STEEL = 200.0e9  # Young's modulus (Pa)
I_SECTION = 8.0e-5  # second moment of area (m^4), 8.0e7 mm^4
EI_DEFAULT = E_STEEL * I_SECTION  # flexural rigidity (N m^2)
N_ELEMENTS = 240  # elements of the base mesh (key points are added to it)

BRIDGE = 10.0  # simple span crossed by a vehicle (m)
AXLES = [
    (0.0, 80 * KN),
    (3.0, 40 * KN),
]  # (distance from the heavy axle in m, load in N)
T_SECTION = [(30.0, 170.0), (200.0, 30.0)]  # web and flange, width x height (mm)
# Typical E/G: isotropic with nu = 0.3; EN 338 class C24; carbon-epoxy along the fibres
E_OVER_G = {"steel": 2.6, "softwood": 16.0, "carbon-epoxy": 27.0}


@dataclass
class Beam:
    """A straight beam on 0 <= x <= length.

    supports: list of (x, kind) with kind "pin", "roller" or "fixed".
    point_loads: list of (x, P), P in N, positive downward.
    couples: list of (x, C), C in N m, positive clockwise.
    distributed: list of (x1, x2, w1, w2), linearly varying load in N/m,
    positive downward, from w1 at x1 to w2 at x2.
    """

    length: float  # m
    ei: float = EI_DEFAULT  # N m^2
    supports: list = field(default_factory=list)
    point_loads: list = field(default_factory=list)
    couples: list = field(default_factory=list)
    distributed: list = field(default_factory=list)

    def key_points(self):
        """Positions where a support or a load starts, ends or acts."""
        points = {0.0, self.length}
        points.update(x for x, _ in self.supports)
        points.update(x for x, _ in self.point_loads)
        points.update(x for x, _ in self.couples)
        for x1, x2, _, _ in self.distributed:
            points.update((x1, x2))
        return np.array(sorted(points))


@dataclass
class Reaction:
    """Support reaction: force in N (positive up), couple in N m (positive clockwise)."""

    x: float
    force: float
    couple: float = 0.0


def element_stiffness(ei, h):
    """Stiffness matrix of a Hermite beam element, DOFs (v1, theta1, v2, theta2)."""
    return (ei / h**3) * np.array(
        [
            [12.0, 6 * h, -12.0, 6 * h],
            [6 * h, 4 * h**2, -6 * h, 2 * h**2],
            [-12.0, -6 * h, 12.0, -6 * h],
            [6 * h, 2 * h**2, -6 * h, 4 * h**2],
        ]
    )


def hermite_shapes(xi, h):
    """Hermite cubic shape functions on an element of length h, xi in [0, 1]."""
    return np.array(
        [
            1 - 3 * xi**2 + 2 * xi**3,
            h * (xi - 2 * xi**2 + xi**3),
            3 * xi**2 - 2 * xi**3,
            h * (-(xi**2) + xi**3),
        ]
    )


def load_intensity(beam, x):
    """Distributed load w(x) in N/m (positive downward); right-continuous at ends."""
    x = np.asarray(x, dtype=float)
    w = np.zeros_like(x)
    for x1, x2, w1, w2 in beam.distributed:
        inside = (x >= x1) & (x < x2)
        w[inside] += w1 + (w2 - w1) * (x[inside] - x1) / (x2 - x1)
    return w


def build_mesh(beam, n_elements=N_ELEMENTS):
    """Uniform nodes plus every key point, so loads and supports sit on nodes."""
    nodes = np.union1d(np.linspace(0.0, beam.length, n_elements + 1), beam.key_points())
    keep = np.concatenate(([True], np.diff(nodes) > 1e-9 * beam.length))
    return nodes[keep]


def node_index(nodes, x):
    """Index of the node at position x."""
    i = int(np.argmin(np.abs(nodes - x)))
    if abs(nodes[i] - x) > 1e-9 * max(1.0, nodes[-1]):
        raise ValueError(f"no node at x = {x}")
    return i


def assemble(beam, nodes):
    """Global stiffness matrix and consistent load vector (upward force, ccw moment)."""
    n_dof = 2 * len(nodes)
    k = np.zeros((n_dof, n_dof))
    f = np.zeros(n_dof)
    gauss_xi = 0.5 * (1 + np.array([-np.sqrt(3 / 5), 0.0, np.sqrt(3 / 5)]))
    gauss_wt = 0.5 * np.array([5 / 9, 8 / 9, 5 / 9])
    for e in range(len(nodes) - 1):
        h = nodes[e + 1] - nodes[e]
        dofs = slice(2 * e, 2 * e + 4)
        k[dofs, dofs] += element_stiffness(beam.ei, h)
        # Three-point Gauss is exact for a cubic shape function times a linear load.
        w = load_intensity(beam, nodes[e] + gauss_xi * h)
        f[dofs] -= h * hermite_shapes(gauss_xi, h) @ (gauss_wt * w)
    for x, p in beam.point_loads:
        f[2 * node_index(nodes, x)] -= p
    for x, c in beam.couples:
        f[2 * node_index(nodes, x) + 1] -= c  # clockwise couple = negative ccw moment
    return k, f


def constrained_dofs(beam, nodes):
    """Degrees of freedom fixed to zero by the supports."""
    fixed = []
    for x, kind in beam.supports:
        i = node_index(nodes, x)
        if kind in ("pin", "roller"):
            fixed.append(2 * i)
        elif kind == "fixed":
            fixed.extend((2 * i, 2 * i + 1))
        else:
            raise ValueError(f"unknown support kind {kind!r}")
    return np.array(fixed, dtype=int)


def solve_beam(beam, n_elements=N_ELEMENTS):
    """Solve K u = f with the support constraints.

    Returns (nodes, deflection v in m, rotation theta in rad, reactions).
    """
    nodes = build_mesh(beam, n_elements)
    k, f = assemble(beam, nodes)
    fixed = constrained_dofs(beam, nodes)
    free = np.setdiff1d(np.arange(len(f)), fixed)
    u = np.zeros_like(f)
    u[free] = np.linalg.solve(k[np.ix_(free, free)], f[free])
    residual = k @ u - f  # reaction forces (up) and ccw reaction moments
    reactions = []
    for x, kind in beam.supports:
        i = node_index(nodes, x)
        couple = -residual[2 * i + 1] if kind == "fixed" else 0.0
        reactions.append(Reaction(x, residual[2 * i], couple))
    return nodes, u[0::2], u[1::2], reactions


def macaulay(x, a, n):
    """Singularity function <x - a>^n, equal to 1 for x >= a when n = 0."""
    s = np.asarray(x, dtype=float) - a
    if n == 0:
        return (s >= 0).astype(float)
    return np.where(s > 0, s, 0.0) ** n


def internal_forces(beam, reactions, x):
    """Shear V(x) in N and moment M(x) in N m from singularity functions."""
    v = np.zeros_like(np.asarray(x, dtype=float))
    m = np.zeros_like(v)
    forces = [(r.x, r.force) for r in reactions] + [
        (a, -p) for a, p in beam.point_loads
    ]
    for a, force in forces:
        v += force * macaulay(x, a, 0)
        m += force * macaulay(x, a, 1)
    couples = [(r.x, r.couple) for r in reactions] + list(beam.couples)
    for a, c in couples:
        m += c * macaulay(x, a, 0)
    for x1, x2, w1, w2 in beam.distributed:
        s = (w2 - w1) / (x2 - x1)  # load slope (N/m^2)
        v -= w1 * macaulay(x, x1, 1) + s / 2 * macaulay(x, x1, 2)
        v += w2 * macaulay(x, x2, 1) + s / 2 * macaulay(x, x2, 2)
        m -= w1 / 2 * macaulay(x, x1, 2) + s / 6 * macaulay(x, x1, 3)
        m += w2 / 2 * macaulay(x, x2, 2) + s / 6 * macaulay(x, x2, 3)
    return v, m


def evaluation_points(beam, n=1200):
    """Fine grid with a point just left of every key point, to draw the jumps."""
    keys = beam.key_points()
    left = np.nextafter(keys[1:], -np.inf)
    return np.union1d(np.linspace(0.0, beam.length, n), np.concatenate((keys, left)))


def equilibrium_residual(beam, reactions):
    """Net upward force (N) and net ccw moment about x = 0 (N m); both should vanish."""
    force = sum(r.force for r in reactions) - sum(p for _, p in beam.point_loads)
    moment = sum(r.force * r.x - r.couple for r in reactions)
    moment -= sum(p * a for a, p in beam.point_loads) + sum(c for _, c in beam.couples)
    for x1, x2, w1, w2 in beam.distributed:
        force -= 0.5 * (w1 + w2) * (x2 - x1)
        # Integral of w(x) x; the centroid would not exist for w2 = -w1.
        moment -= (x2 - x1) / 6 * (w1 * (2 * x1 + x2) + w2 * (x1 + 2 * x2))
    return force, moment


def overhanging_beam():
    """Pin at A (0), roller at B (6 m), overhang to C (8 m); determinate."""
    return Beam(
        length=8.0,
        supports=[(0.0, "pin"), (6.0, "roller")],
        distributed=[(0.0, 3.0, 10 * KN, 10 * KN)],
        couples=[(4.5, 9 * KN)],
        point_loads=[(8.0, 15 * KN)],
    )


def uniform_beam(start, end):
    """A 6 m beam with 10 kN/m on the given kinds of supports."""
    return Beam(
        length=6.0,
        supports=[(0.0, start), (6.0, end)],
        distributed=[(0.0, 6.0, 10 * KN, 10 * KN)],
    )


def propped_cantilever():
    """Fixed at A (0), roller at B (6 m), uniform 10 kN/m; one redundant."""
    return uniform_beam("fixed", "roller")


def plank():
    """A 3 m plank with a person of 800 N standing 1 m from the left end."""
    supports = [(0.0, "pin"), (3.0, "roller")]
    return Beam(length=3.0, supports=supports, point_loads=[(1.0, 800.0)])


def moving_moment(section, front, loads=AXLES, length=BRIDGE):
    """Moment (N m) at a section of a simple span; `front` is the first axle's x.

    loads is a list of (distance behind the first axle, P). An axle that is not on
    the span contributes nothing. Both arguments may be arrays.
    """
    total = 0.0
    for behind, p in loads:
        a = front + behind
        on_span = (a >= 0) & (a <= length)
        low, high = np.minimum(section, a), np.maximum(section, a)
        total = total + np.where(on_span, p * low * (length - high) / length, 0.0)
    return total


def section_properties(parts):
    """Centroid height, second moment and outer fibres of stacked rectangles.

    parts is a list of (width, height) from bottom to top. Returns (centroid,
    I, total height) in the units of the input.
    """
    widths, heights = np.array(parts, dtype=float).T
    base = np.concatenate(([0.0], np.cumsum(heights)[:-1]))
    area = widths * heights
    middle = base + heights / 2
    centroid = np.sum(area * middle) / np.sum(area)
    inertia = np.sum(widths * heights**3 / 12 + area * (middle - centroid) ** 2)
    return centroid, inertia, heights.sum()


def section_shear(parts, shear, height):
    """Shear stress V Q/(I t) at a height above the bottom of stacked rectangles."""
    centroid, inertia, _ = section_properties(parts)
    base, first_moment, width_here = 0.0, 0.0, parts[0][0]
    for width, h in parts:
        low = max(base, height)
        top = base + h
        if low < top:  # the part of this rectangle above the level
            first_moment += width * (top - low) * ((top + low) / 2 - centroid)
        if base <= height <= top:
            width_here = width
        base = top
    return shear * first_moment / (inertia * width_here)


def shear_deflection_ratio(length_over_depth, e_over_g, kappa=5 / 6):
    """Shear over bending deflection of a rectangular cantilever with a tip load."""
    return e_over_g / (4 * kappa * np.asarray(length_over_depth, dtype=float) ** 2)


def arrow(ax, start, end, color, lw=2.2):
    style = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 14}
    style |= {"shrinkA": 0, "shrinkB": 0}
    ax.annotate("", xy=end, xytext=start, arrowprops=style)


def draw_support(ax, x, kind, size, right_end=False):
    """Draw a pin (triangle), roller (triangle on a line) or fixed wall."""
    if kind == "fixed":
        side = 1 if right_end else -1
        xy = (x if right_end else x - 0.5 * size, -1.5 * size)
        ax.add_patch(
            Rectangle(xy, 0.5 * size, 3 * size, fc="none", ec=C.gray, hatch="////")
        )
        ax.plot([x, x], [-1.5 * size, 1.5 * size], color=C.ink, lw=2)
        return side
    corners = [[x, 0], [x - 0.6 * size, -1.1 * size], [x + 0.6 * size, -1.1 * size]]
    ax.add_patch(Polygon(corners, facecolor=C.light, edgecolor=C.ink))
    if kind == "roller":
        y = -1.4 * size
        ax.plot([x - 0.8 * size, x + 0.8 * size], [y, y], color=C.ink, lw=1.5)
    return 0


def draw_loads(ax, beam, reactions):
    """Schematic of the beam, supports, loads and computed reactions."""
    size = 0.045 * beam.length
    ax.plot([0, beam.length], [0, 0], color=C.ink, lw=5, solid_capstyle="butt")
    for x, kind in beam.supports:
        draw_support(ax, x, kind, size, right_end=x > beam.length / 2)
    for x1, x2, w1, w2 in beam.distributed:
        peak = max(abs(w1), abs(w2))
        xs = np.linspace(x1, x2, max(4, int(10 * (x2 - x1) / beam.length) + 2))
        w = w1 + (w2 - w1) * (xs - x1) / (x2 - x1)
        top = 2.2 * size * w / peak
        ax.fill_between(xs, 0.2 * size, 0.2 * size + top, color=C.blue, alpha=0.15)
        for xi, ti in zip(xs, top, strict=True):
            if abs(ti) > 0.3 * size:
                arrow(ax, (xi, 0.2 * size + ti), (xi, 0.2 * size), C.blue, 1.2)
        text = f"{w1 / KN:g} kN/m" if w1 == w2 else f"{w1 / KN:g} to {w2 / KN:g} kN/m"
        middle = 0.5 * (x1 + x2)
        ax.text(middle, 2.7 * size, text, ha="center", va="bottom", color=C.blue)
    for x, p in beam.point_loads:
        arrow(ax, (x, 3.2 * size), (x, 0.2 * size), C.red)
        ha = "right" if x > 0.9 * beam.length else "center"
        ax.text(x, 3.5 * size, f"{p / KN:g} kN", ha=ha, va="bottom", color=C.red)
    for x, c in beam.couples:
        ends = np.array([[-0.8, 0.4], [0.8, 0.4]]) * size + [x, 0]
        start, end = ends if c > 0 else ends[::-1]
        arc = FancyArrowPatch(
            start,
            end,
            connectionstyle=f"arc3,rad={-0.9 if c > 0 else 0.9}",
            arrowstyle="-|>",
            mutation_scale=14,
            color=C.violet,
            lw=2,
        )
        ax.add_patch(arc)
        ax.text(x, 1.7 * size, f"{abs(c) / KN:g} kN m", ha="center", color=C.violet)
    for r in reactions:
        arrow(ax, (r.x, -4.4 * size), (r.x, -1.8 * size), C.aqua)
        label = f"{r.force / KN:.1f} kN"
        if abs(r.couple) > 1e-6:
            label += f"\n{abs(r.couple) / KN:.1f} kN m"
        left = r.x < 0.95 * beam.length
        dx = (0.02 if left else -0.02) * beam.length
        ha = "left" if left else "right"
        ax.text(r.x + dx, -3.6 * size, label, ha=ha, va="center", color=C.aqua)
    ax.set(xlim=(-0.04 * beam.length, 1.04 * beam.length), ylim=(-5 * size, 5.4 * size))
    ax.axis("off")


def mark_extremes(ax, x, y, unit):
    """Mark and label the largest and the smallest value of a diagram."""
    rounded = np.round(y, 6)  # so the first point of a flat extreme is chosen
    for i, dy in ((int(np.argmax(rounded)), 12), (int(np.argmin(rounded)), -16)):
        if abs(rounded[i]) < 1e-9:
            continue
        ax.plot(x[i], y[i], "o", color=C.ink, ms=6, zorder=5)
        ha = "right" if x[i] > 0.7 * x[-1] else "left"
        ax.annotate(
            f"{y[i]:.1f} {unit}",
            (x[i], y[i]),
            (-6 if ha == "right" else 6, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
        )


def draw_case(axes, beam, title):
    """Fill one column of panels (load, V, M, v) for a beam and return the results."""
    nodes, v_def, _, reactions = solve_beam(beam)
    x = evaluation_points(beam)
    shear, moment = internal_forces(beam, reactions, x)
    draw_loads(axes[0], beam, reactions)
    axes[0].set_title(title)
    panels = (
        (axes[1], x, shear / KN, C.blue, "shear [kN]", "kN"),
        (axes[2], x, moment / KN, C.orange, "moment [kN m]", "kN m"),
        (axes[3], nodes, 1e3 * v_def, C.aqua, "deflection [mm]", "mm"),
    )
    for ax, position, values, color, label, unit in panels:
        ax.plot(position, values, color=color)
        if ax is not axes[3]:
            ax.fill_between(position, values, color=color, alpha=0.2, lw=0)
        ax.axhline(0, color=C.gray, lw=1)
        ax.set(ylabel=label, xlim=(-0.04 * beam.length, 1.04 * beam.length))
        ax.margins(y=0.25)
        mark_extremes(ax, position, values, unit)
    axes[3].set_xlabel("x [m]")
    return nodes, v_def, reactions, x, shear, moment


def plot_plank(cut=2.0):
    """Free bodies of the plank and of its left part, with the diagrams."""
    beam = plank()
    _, _, _, (left, right) = solve_beam(beam)
    x = evaluation_points(beam)
    shear, moment = internal_forces(beam, (left, right), x)
    v_cut, m_cut = internal_forces(beam, (left, right), np.array([cut]))
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 5.6), width_ratios=[1.25, 1])
    scale = 1 / 900.0  # drawing height per newton
    for ax, end in ((axes[0, 0], beam.length), (axes[1, 0], cut)):
        ax.add_patch(Rectangle((0, -0.05), end, 0.1, fc=C.light, ec=C.ink))
        arrow(ax, (1.0, 0.07 + 800 * scale), (1.0, 0.07), C.red)
        ax.text(1.07, 0.6, "800 N", color=C.red)
        arrow(ax, (0, -0.07 - left.force * scale), (0, -0.07), C.aqua)
        ax.text(0.07, -0.5, f"{left.force:.0f} N", color=C.aqua)
        ax.set(xlim=(-0.2, 3.3), ylim=(-0.85, 1.1))
        ax.axis("off")
    whole, part = axes[:, 0]
    arrow(whole, (3, -0.07 - right.force * scale), (3, -0.07), C.aqua)
    whole.text(2.93, -0.4, f"{right.force:.0f} N", color=C.aqua, ha="right")
    whole.plot([cut, cut], [-0.3, 0.3], "--", color=C.gray, lw=1.5)
    whole.set_title("The whole plank")
    down = -v_cut[0]  # on the right face a negative V points up
    arrow(part, (cut + 0.03, 0.0), (cut + 0.03, down * scale), C.blue)
    part.text(cut - 0.07, 0.25, f"{down:.0f} N", color=C.blue, ha="right")
    bend = FancyArrowPatch(
        (cut + 0.12, -0.22),
        (cut + 0.12, 0.22),
        connectionstyle="arc3,rad=0.8",
        arrowstyle="-|>",
        mutation_scale=16,
        color=C.orange,
        lw=2.2,
    )
    part.add_patch(bend)
    part.text(cut + 0.42, 0, f"{m_cut[0]:.0f} N m", color=C.orange, va="center")
    part.set_title(f"Cut {cut:.0f} m from the left: what the rest has to supply")
    for ax, values, color, label in (
        (axes[0, 1], shear, C.blue, "shear [N]"),
        (axes[1, 1], moment, C.orange, "moment [N m]"),
    ):
        ax.plot(x, values, color=color)
        ax.fill_between(x, values, color=color, alpha=0.2, lw=0)
        ax.axhline(0, color=C.gray, lw=1)
        ax.axvline(cut, color=C.gray, lw=1.5, ls="--")
        ax.set_ylabel(label)
    axes[0, 1].set_title("The same for every cut")
    axes[1, 1].set_xlabel("position of the cut [m]")
    fig.tight_layout()
    return fig


def plot_moving_load():
    """Moments under a two-axle vehicle crossing a simple span."""
    x = np.linspace(0, BRIDGE, 401)
    spacing = AXLES[-1][0]
    fronts = np.linspace(-spacing, BRIDGE, 1301)
    grid = moving_moment(x[None, :], fronts[:, None])
    envelope = grid.max(axis=0)
    fig, ax = plt.subplots(figsize=(9, 4.6))
    for front, color in ((1.0, C.aqua), (4.5, C.orange), (7.0, C.violet)):
        ax.plot(x, moving_moment(x, front) / KN, color=color, lw=1.6)
        for behind, p in AXLES:
            if 0 <= front + behind <= BRIDGE:
                y = moving_moment(front + behind, front) / KN
                ax.plot(front + behind, y, "v", color=color, ms=6 + p / 16e3)
        peak = moving_moment(front, front) / KN
        ax.text(front, 10, f"{front:g} m", color=color, ha="center")
        ax.plot([front, front], [28, peak], ":", color=color, lw=1)
    ax.plot(x, envelope / KN, color=C.blue, lw=3)
    ax.text(5, envelope.max() / KN + 10, "worst case at each section", color=C.blue)
    ax.set(
        xlabel="section of the bridge [m]",
        ylabel="bending moment [kN m]",
        xlim=(0, BRIDGE),
        ylim=(0, 285),
        title="Heavy axle at 1, 4.5 and 7 m: the envelope collects the worst",
    )
    fig.tight_layout()
    return fig


def plot_section_stress(moment=10e6, shear=50e3):
    """Section, bending stress and shear stress of the T-beam (N and mm)."""
    centroid, inertia, height = section_properties(T_SECTION)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.8), sharey=True)
    base = 0.0
    for width, h in T_SECTION:
        axes[0].add_patch(Rectangle((-width / 2, base), width, h, fc=C.light, ec=C.ink))
        base += h
    y = np.linspace(0, height, 401)
    sigma = -moment * (y - centroid) / inertia
    tau = np.array([section_shear(T_SECTION, shear, level) for level in y])
    for ax, values, color in ((axes[1], sigma, C.blue), (axes[2], tau, C.orange)):
        ax.plot(values, y, color=color)
        ax.fill_betweenx(y, values, color=color, alpha=0.2, lw=0)
        ax.axvline(0, color=C.gray, lw=1)
    for ax in axes:
        ax.axhline(centroid, color=C.red, lw=1.5, ls="--")
    axes[0].text(-105, centroid - 12, f"{centroid:.0f} mm", color=C.red)
    axes[1].text(1, height - 14, f"{sigma[-1]:.1f} MPa", color=C.blue)
    axes[1].text(-1, 6, f"{sigma[0]:.1f} MPa", ha="right", color=C.blue)
    axes[2].text(tau.max() - 0.4, centroid - 20, f"{tau.max():.1f} MPa", ha="right")
    axes[0].set(
        xlim=(-110, 110),
        ylim=(0, height),
        xlabel="[mm]",
        ylabel="height above the bottom [mm]",
        title="Section",
    )
    axes[1].set(xlabel="bending stress [MPa]", title="From 10 kN m")
    axes[2].set(xlabel="shear stress [MPa]", title="From 50 kN", xlim=(0, 13.5))
    fig.tight_layout()
    return fig


def plot_supports():
    """The same beam and load on three kinds of supports."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for (start, end), color, label in (
        (("pin", "roller"), C.blue, "simply supported"),
        (("fixed", "roller"), C.orange, "fixed at the left"),
        (("fixed", "fixed"), C.aqua, "fixed at both ends"),
    ):
        beam = uniform_beam(start, end)
        nodes, v, _, reactions = solve_beam(beam)
        x = evaluation_points(beam)[:-1]
        moment = internal_forces(beam, reactions, x)[1]
        left.plot(nodes, 1e3 * v, color=color, label=label)
        right.plot(x, moment / KN, color=color)
        i = int(np.argmin(v))
        left.plot(nodes[i], 1e3 * v[i], "o", color=color, ms=7)
        left.annotate(
            f"{-1e3 * v[i]:.1f} mm",
            (nodes[i], 1e3 * v[i]),
            (0, -17),
            textcoords="offset points",
            ha="center",
            color=color,
        )
    for ax in (left, right):
        ax.axhline(0, color=C.gray, lw=1)
        ax.set_xlabel("x [m]")
    left.set(ylabel="deflection [mm]", title="Clamping an end stiffens the beam")
    left.set_ylim(-12.5, 0.6)
    right.set(ylabel="moment [kN m]", title="... and moves the moment to the clamp")
    left.legend(fontsize=10, loc="lower right")
    fig.tight_layout()
    return fig


def plot_shear_deflection():
    """Shear deflection of a rectangular cantilever relative to bending."""
    ratio = np.linspace(2, 20, 200)
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    for (name, e_over_g), color in zip(E_OVER_G.items(), (C.blue, C.orange, C.aqua)):
        percent = 100 * shear_deflection_ratio(ratio, e_over_g)
        ax.semilogy(ratio, percent, color=color, label=f"{name}, E/G = {e_over_g:g}")
    ax.legend()
    ax.axhline(5, color=C.gray, lw=1, ls="--")
    ax.set(
        xlabel="length / depth of the cantilever",
        ylabel="shear deflection [% of bending deflection]",
        xlim=(2, 20),
        title="What the simple theory leaves out",
    )
    ax.set_xticks([2, 5, 10, 15, 20])
    ax.set_yticks([0.1, 1, 5, 10, 100], ["0.1", "1", "5", "10", "100"])
    fig.tight_layout()
    return fig


def report(name, beam, nodes, v_def, reactions, x, shear, moment):
    """Print reactions, extreme values and the equilibrium check."""
    print(name)
    for r in reactions:
        extra = f", couple {r.couple / KN:+.3f} kN m (+ = cw)" if r.couple else ""
        print(f"  reaction at x = {r.x:.2f} m: {r.force / KN:+.3f} kN{extra}")
    i_max, i_min = np.argmax(moment), np.argmin(moment)
    print(f"  M_max = {moment[i_max] / KN:+.3f} kN m at x = {x[i_max]:.3f} m")
    print(f"  M_min = {moment[i_min] / KN:+.3f} kN m at x = {x[i_min]:.3f} m")
    print(f"  |V|_max = {np.abs(shear).max() / KN:.3f} kN")
    j = np.argmax(np.abs(v_def))
    print(f"  extreme deflection {v_def[j] * 1e3:+.3f} mm at x = {nodes[j]:.3f} m")
    force, mom = equilibrium_residual(beam, reactions)
    print(f"  equilibrium residuals: {force:.2e} N, {mom:.2e} N m")


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    cases = [
        ("Overhanging beam", overhanging_beam()),
        ("Propped cantilever", propped_cantilever()),
    ]
    fig, axes = plt.subplots(4, 2, figsize=(12.5, 11), height_ratios=[1.3, 1, 1, 1])
    for col, (title, beam) in enumerate(cases):
        results = draw_case(axes[:, col], beam, title)
        report(title, beam, *results)
    fig.tight_layout()

    x = np.linspace(0, BRIDGE, 1001)
    worst = moving_moment(x, x)
    print(
        f"vehicle on the bridge: largest moment {worst.max() / KN:.1f} kN m under the "
        f"heavy axle at {x[worst.argmax()]:.2f} m"
    )
    centroid, inertia, _ = section_properties(T_SECTION)
    print(f"T-section: centroid {centroid:.1f} mm, I = {inertia:.4g} mm^4")
    figures = {
        "beams_shear_moment_diagrams.png": fig,
        "beams_plank_cut.png": plot_plank(),
        "beams_moving_load.png": plot_moving_load(),
        "beams_section_stress.png": plot_section_stress(),
        "beams_support_comparison.png": plot_supports(),
        "beams_shear_deflection.png": plot_shear_deflection(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
