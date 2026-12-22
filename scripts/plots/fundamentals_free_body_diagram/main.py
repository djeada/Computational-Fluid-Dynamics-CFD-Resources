"""Turn a loaded, supported beam into its free-body diagram and solve for the reactions.

An 8 m beam has a pin at A and a roller at B. It carries an inclined 20 kN
point load and a 5 kN/m uniform load over its last 3 m. The supports are
replaced by the unknown reactions A_x, A_y and B_y, which follow from the
three equilibrium equations of a planar rigid body. The beam is then cut to
find the forces inside it. Two smaller examples follow: a wall crane whose
trolley moves along the boom, and a plank bridge treated as a rigid, an
elastic and a moving system.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

LENGTH = 8.0  # beam length (m); pin at x = 0, roller at x = LENGTH
POINT_LOADS = ((3.0, 20.0, -60.0),)  # (x m, magnitude kN, angle deg from +x)
DISTRIBUTED_LOADS = ((5.0, 8.0, 5.0, 5.0),)  # (x0 m, x1 m, w0 kN/m, w1 kN/m), downward
ARROW_SCALE = 0.08  # drawing length per kN (m/kN)
BOOM_LENGTH = 3.0  # wall crane: horizontal boom from the wall pin A to the tip B (m)
CABLE_HEIGHT = 2.0  # height of the cable anchor C above the pin (m)
HOIST_LOAD = 10.0  # kN
GRAVITY = 9.81  # m/s^2
PLANK_SPAN = 4.0  # m
PLANK_SECTION = (0.30, 0.05)  # width, thickness (m), laid flat
PLANK_MODULUS = 11e9  # mean Young's modulus of C24 softwood (Pa)
PLANK_STRENGTH = 24e6  # characteristic bending strength of C24 softwood (Pa)
WALKER_MASS = 80.0  # kg


def point_load_components(loads=POINT_LOADS):
    """Return (x, F_x, F_y) in m and kN for each point load."""
    return [
        (x, p * np.cos(np.radians(a)), p * np.sin(np.radians(a))) for x, p, a in loads
    ]


def distributed_moment(x0, x1, w0, w1):
    """First moment (kN m) of a linearly varying downward load about x = 0.

    Unlike resultant times centroid it is also defined for a load whose two
    halves cancel, w1 = -w0, which is a pure couple.
    """
    return (x1 - x0) * (x0 * (w0 + w1) / 2 + (x1 - x0) * (w0 + 2 * w1) / 6)


def distributed_resultant(x0, x1, w0, w1):
    """Resultant (kN, downward) and centroid (m) of a linearly varying load.

    When the resultant is zero there is no centroid and the midpoint is
    returned; use `distributed_moment` to keep the couple of such a load.
    """
    resultant = 0.5 * (w0 + w1) * (x1 - x0)
    if resultant == 0.0:
        return 0.0, 0.5 * (x0 + x1)
    centroid = x0 + (x1 - x0) * (w0 + 2.0 * w1) / (3.0 * (w0 + w1))
    return resultant, centroid


def beam_reactions(
    length=LENGTH, point_loads=POINT_LOADS, distributed=DISTRIBUTED_LOADS
):
    """Solve a pin-roller beam: return A_x, A_y, B_y in kN (positive right and up).

    Equilibrium: sum F_x = 0, sum F_y = 0 and sum M_A = 0 (counterclockwise
    positive), with every applied load acting on the beam axis y = 0.
    """
    fx = fy = moment_a = 0.0
    for x, px, py in point_load_components(point_loads):
        fx += px
        fy += py
        moment_a += x * py
    for x0, x1, w0, w1 in distributed:
        fy -= distributed_resultant(x0, x1, w0, w1)[0]
        moment_a -= distributed_moment(x0, x1, w0, w1)
    b_y = -moment_a / length
    a_y = -fy - b_y
    a_x = -fx
    return a_x, a_y, b_y


def equilibrium_residual(
    reactions, length=LENGTH, point_loads=POINT_LOADS, distributed=DISTRIBUTED_LOADS
):
    """Return (sum F_x, sum F_y, sum M_B) with the reactions included; all should vanish."""
    a_x, a_y, b_y = reactions
    fx, fy = a_x, a_y + b_y
    moment_b = -a_y * length  # A_y at distance L to the left of B
    for x, px, py in point_load_components(point_loads):
        fx += px
        fy += py
        moment_b += (x - length) * py
    for x0, x1, w0, w1 in distributed:
        r = distributed_resultant(x0, x1, w0, w1)[0]
        fy -= r
        moment_b -= distributed_moment(x0, x1, w0, w1) - length * r
    return fx, fy, moment_b


def internal_forces(x):
    """N, V (kN) and M (kN m) in the example beam, from the free body left of x.

    N is positive in tension, V positive downward on the cut face of the left
    part, M positive when the beam sags. Only the part of the distributed load
    that lies on the free body is counted.
    """
    a_x, a_y, _ = beam_reactions()
    normal, shear, moment = -a_x, a_y, a_y * x
    for xp, px, py in point_load_components():
        if xp < x:
            normal -= px
            shear += py
            moment += py * (x - xp)
    for x0, x1, w0, w1 in DISTRIBUTED_LOADS:
        if x0 < x:
            end = min(x, x1)
            w_end = w0 + (w1 - w0) * (end - x0) / (x1 - x0)
            r = distributed_resultant(x0, end, w0, w_end)[0]
            shear -= r
            moment -= r * x - distributed_moment(x0, end, w0, w_end)
    return normal, shear, moment


def moment_resultant_too_early(x):
    """The bending moment one gets by lumping the distributed load before cutting."""
    moment = beam_reactions()[1] * x
    for xp, _, py in point_load_components():
        moment += py * max(x - xp, 0.0)
    for load in DISTRIBUTED_LOADS:
        r, xc = distributed_resultant(*load)
        moment -= r * max(x - xc, 0.0)
    return moment


def boom_forces(x, load=HOIST_LOAD, length=BOOM_LENGTH, height=CABLE_HEIGHT):
    """Cable tension and pin reaction (T, A_x, A_y) in kN with the trolley at x."""
    slope = np.hypot(length, height)
    tension = load * x / (length * height / slope)
    return tension, tension * length / slope, load - tension * height / slope


def plank(drop=0.0, mass=WALKER_MASS, span=PLANK_SPAN):
    """Deflection (m) and bending stress (Pa) at midspan under a person at midspan.

    `drop` is None for a person standing still. Otherwise the person arrives
    from that height (m) and the plank stops the fall like a spring, which
    multiplies the static values by 1 + sqrt(1 + 2 h / delta). The mass of the
    plank and the give of the legs are neglected.
    """
    b, t = PLANK_SECTION
    load = mass * GRAVITY
    sag = load * span**3 / (48 * PLANK_MODULUS * b * t**3 / 12)
    stress = load * span / 4 / (b * t**2 / 6)
    factor = 1.0 if drop is None else 1 + np.sqrt(1 + 2 * drop / sag)
    return factor * sag, factor * stress


def arrow(ax, start, end, color, lw=2.6, ls="-", scale=16):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": scale}
    props |= {"shrinkA": 0, "shrinkB": 0, "linestyle": ls}
    ax.annotate("", end, start, arrowprops=props)


def draw_pin(ax, x, y, size=0.3):
    tri = [[x, y], [x - size, y - 1.6 * size], [x + size, y - 1.6 * size]]
    ax.add_patch(Polygon(tri, fc="white", ec=C.gray, lw=1.5))
    ground(ax, x, y - 1.6 * size, 2 * size)


def draw_roller(ax, x, y, size=0.24):
    ax.add_patch(Circle((x, y - size), size, fc="white", ec=C.gray, lw=1.5))
    ground(ax, x, y - 2 * size, 2.4 * size)


def ground(ax, x, y, half):
    """Hatched ground line centred at x."""
    ax.plot([x - half, x + half], [y, y], color=C.gray, lw=1.5)
    for t in np.linspace(x - half, x + 0.8 * half, 6):
        ax.plot([t, t - 0.15], [y, y - 0.18], color=C.gray, lw=0.8)


def make_figure(reactions):
    """The beam as built, and the same beam with its supports replaced by forces."""
    a_x, a_y, b_y = reactions
    fig, (space, fbd) = plt.subplots(2, 1, figsize=(9, 6.6))
    for ax in (space, fbd):
        ax.add_patch(Rectangle((0, 0), LENGTH, 0.25, fc=C.light, ec=C.gray, zorder=2))
        for x, px, py in point_load_components():
            tail = np.array([x, 0.25]) - ARROW_SCALE * np.array([px, py])
            arrow(ax, tail, (x, 0.25), C.blue)
            ax.text(tail[0] + 0.15, tail[1], "20 kN", color=C.blue, va="center")
            ax.text(x - 0.33, 0.38, r"$60^\circ$", color=C.gray, ha="right", size=11)
            ax.plot([x - 1.1, x], [0.25, 0.25], color=C.gray, lw=1)
        for x0, x1, w0, _ in DISTRIBUTED_LOADS:
            ax.plot([x0, x1], [0.95, 0.95], color=C.blue, lw=1.5)
            for xi in np.linspace(x0, x1, 7):
                arrow(ax, (xi, 0.95), (xi, 0.25), C.blue, 1.2, scale=10)
            ax.text((x0 + x1) / 2, 1.05, f"{w0:.0f} kN/m", color=C.blue, ha="center")
        ax.set(xlim=(-1.6, LENGTH + 1.6), aspect="equal")
        ax.axis("off")
    draw_pin(space, 0, 0)
    draw_roller(space, LENGTH, 0)
    space.text(-0.45, 0.1, "A")
    space.text(LENGTH + 0.2, 0.1, "B")
    for x0, x1, y in ((0, 3, -1.05), (3, 5, -1.05), (5, 8, -1.05)):
        props = {"arrowstyle": "<->", "color": C.gray, "lw": 1}
        space.annotate("", (x0, y), (x1, y), arrowprops=props)
        space.text((x0 + x1) / 2, y + 0.07, f"{x1 - x0} m", color=C.gray, ha="center")
    space.set_ylim(-1.2, 1.9)
    space.set_title("The beam on its supports")

    k = ARROW_SCALE
    arrow(fbd, (0, 0.125), (k * a_x, 0.125), C.orange)
    arrow(fbd, (0, -k * a_y), (0, 0), C.orange)
    arrow(fbd, (LENGTH, -k * b_y), (LENGTH, 0), C.orange)
    fbd.text(-0.4, 0.28, f"{abs(a_x):.1f} kN", color=C.orange, ha="center")
    fbd.text(0.12, -0.8, f"{a_y:.1f} kN", color=C.orange)
    fbd.text(LENGTH - 0.12, -0.8, f"{b_y:.1f} kN", color=C.orange, ha="right")
    fbd.set_ylim(-1.6, 1.9)
    fbd.set_title("Its free-body diagram: supports out, forces in")
    fig.tight_layout()
    return fig


def plot_section_cut():
    """Internal forces along the beam and the error of lumping the load too early."""
    x = np.linspace(1e-6, LENGTH - 1e-6, 1601)
    n, v, m = np.array([internal_forces(xi) for xi in x]).T
    wrong = np.array([moment_resultant_too_early(xi) for xi in x])
    fig, axes = plt.subplots(3, 1, figsize=(8, 7), sharex=True, height_ratios=[1, 1, 2])
    for ax, y, name in zip(axes, (n, v), ("N [kN]", "V [kN]"), strict=False):
        ax.fill_between(x, 0, y, color=C.blue, alpha=0.15)
        ax.plot(x, y, color=C.blue)
        ax.set_ylabel(name)
    ax = axes[2]
    ax.fill_between(x, 0, m, color=C.blue, alpha=0.15)
    ax.plot(x, m, color=C.blue, label="load cut together with the beam")
    ax.plot(x, wrong, "--", color=C.red, label="load lumped before cutting")
    ax.set(xlabel="position of the cut x [m]", ylabel="M [kN·m]", xlim=(0, LENGTH))
    ax.legend(loc="lower center")
    for ax in axes:
        ax.axhline(0, color=C.gray, lw=0.8)
        for xc in (2, 4):
            ax.axvline(xc, color=C.gray, lw=1, ls=":")
    axes[0].set_title("What each cut would reveal")
    fig.align_ylabels()
    fig.tight_layout()
    return fig


def plot_boom():
    """Free-body diagrams of a wall crane with the load at the tip and at midspan."""
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.0), width_ratios=[1, 1.15, 1.15])
    scale = 0.075  # m/kN
    unit = np.array([-BOOM_LENGTH, CABLE_HEIGHT]) / np.hypot(BOOM_LENGTH, CABLE_HEIGHT)
    ax = axes[0]
    ax.plot([0, 0], [-0.8, 2.4], color=C.gray, lw=5)
    ax.plot([0, BOOM_LENGTH], [0, 0], color=C.gray, lw=6, solid_capstyle="round")
    ax.plot([0, BOOM_LENGTH], [CABLE_HEIGHT, 0], color=C.ink, lw=1.5)
    ax.plot([1.5, 1.5], [0, -0.5], color=C.ink, lw=1.2)
    ax.add_patch(Rectangle((1.25, -0.85), 0.5, 0.35, fc=C.blue))
    ax.text(1.85, -0.75, "10 kN", color=C.blue)
    for x, y, name in ((-0.35, -0.1, "A"), (3.1, 0.05, "B"), (-0.35, 1.9, "C")):
        ax.text(x, y, name)
    ax.set_title("Wall crane")
    for ax, x in zip(axes[1:], (BOOM_LENGTH, BOOM_LENGTH / 2), strict=True):
        tension, a_x, a_y = boom_forces(x)
        ax.plot([0, BOOM_LENGTH], [0, 0], color=C.light, lw=8, solid_capstyle="round")
        arrow(ax, (x, 0), (x, -scale * HOIST_LOAD), C.blue)
        ax.text(x + 0.1, -0.75, "10 kN", color=C.blue)
        tip = np.array([BOOM_LENGTH, 0]) + scale * tension * unit
        arrow(ax, (BOOM_LENGTH, 0), tip, C.orange)
        ax.text(2.55, 0.6 if x < 3 else 0.85, f"{tension:.1f} kN", color=C.orange)
        arrow(ax, (-scale * a_x, 0), (0, 0), C.orange)
        ax.text(-1.2, 0.14, f"{a_x:.1f} kN", color=C.orange)
        if a_y > 1e-9:
            arrow(ax, (0, -scale * a_y), (0, 0), C.orange)
            ax.text(0.1, -0.4, f"{a_y:.1f} kN", color=C.orange)
    axes[1].set_title("Load at the tip: two-force member")
    axes[2].set_title("Load halfway: no longer")
    for ax in axes:
        ax.set(xlim=(-1.3, 3.9), ylim=(-1.0, 2.5), aspect="equal")
        ax.axis("off")
    axes[0].set_xlim(-0.6, 3.6)
    fig.tight_layout()
    return fig


def plot_plank():
    """A person on a plank: rigid and elastic shape, and the stress after a hop."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11.5, 4.3), width_ratios=[1.15, 1])
    x = np.linspace(0, PLANK_SPAN, 101)
    sag, _ = plank(None)
    s = np.minimum(x, PLANK_SPAN - x) / PLANK_SPAN
    shape = -sag * (3 * s - 4 * s**3)
    magnify = 10
    ax.plot(x, 0 * x, "--", color=C.gray, lw=1.5)
    ax.plot(x, magnify * shape, color="#b98b57", lw=6, solid_capstyle="round")
    mid = magnify * -sag
    ax.add_patch(Circle((2, mid + 1.12), 0.13, fc=C.gray))
    ax.plot([2, 2, 1.85], [mid + 1.0, mid + 0.5, mid + 0.06], color=C.gray, lw=4)
    ax.plot([2, 2.15], [mid + 0.5, mid + 0.06], color=C.gray, lw=4)
    load = WALKER_MASS * GRAVITY
    arrow(ax, (2, mid - 0.05), (2, mid - 0.65), C.blue)
    ax.text(2.08, mid - 0.55, f"{load:.0f} N", color=C.blue)
    for xs, ha, dx in ((0, "left", 0.1), (PLANK_SPAN, "right", -0.1)):
        arrow(ax, (xs, -0.38), (xs, -0.05), C.orange)
        ax.text(xs + dx, -0.42, f"{load / 2:.0f} N", color=C.orange, ha=ha)
    ax.text(0.15, 0.08, "rigid model", color=C.gray)
    ax.text(
        0.35,
        -0.6,
        "elastic model,\nsag drawn\n10 times too large",
        color="#94672f",
        va="top",
        size=11,
    )
    ax.set(xlim=(-0.2, 4.2), ylim=(-1.1, 1.05), aspect="equal")
    ax.set_title("One plank, two models")
    ax.axis("off")

    drop = np.linspace(0, 0.3, 200)
    stress = np.array([plank(h)[1] for h in drop]) / 1e6
    curve.plot(100 * drop, stress, color=C.blue, label="landing with stiff legs")
    curve.axhline(plank(None)[1] / 1e6, color=C.gray, ls="--", label="standing still")
    curve.axhline(PLANK_STRENGTH / 1e6, color=C.red, label="characteristic strength")
    curve.set(
        xlabel="height of the hop [cm]",
        ylabel="largest bending stress [MPa]",
        title="Moving loads need a third model",
        xlim=(0, 30),
        ylim=(0, 42),
    )
    curve.legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    reactions = beam_reactions()
    a_x, a_y, b_y = reactions
    print(f"A_x = {a_x:.3f} kN, A_y = {a_y:.3f} kN, B_y = {b_y:.3f} kN")
    fx, fy, mb = equilibrium_residual(reactions)
    print(
        f"check: sum F_x = {fx:.1e} kN, sum F_y = {fy:.1e} kN, sum M_B = {mb:.1e} kN m"
    )
    for x in (2.0, 4.0, 6.5):
        n, v, m = internal_forces(x)
        print(f"cut at {x} m: N = {n:.2f} kN, V = {v:.2f} kN, M = {m:.2f} kN m")
    print(
        f"load lumped too early, x = 6.5 m: {moment_resultant_too_early(6.5):.2f} kN m"
    )
    for x in (BOOM_LENGTH, BOOM_LENGTH / 2):
        t, ax, ay = boom_forces(x)
        print(f"boom, trolley at {x} m: T = {t:.2f}, A_x = {ax:.2f}, A_y = {ay:.2f} kN")
    for drop, name in ((None, "standing"), (0.0, "sudden"), (0.1, "10 cm hop")):
        sag, stress = plank(drop)
        print(f"plank, {name}: sag {1e3 * sag:.1f} mm, stress {stress / 1e6:.2f} MPa")
    figures = {
        "fundamentals_free_body_diagram.png": make_figure(reactions),
        "section_cut.png": plot_section_cut(),
        "boom_free_bodies.png": plot_boom(),
        "plank_models.png": plot_plank(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
