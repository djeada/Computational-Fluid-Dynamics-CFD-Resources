"""Solve a plane pin-jointed truss by the method of joints and by direct stiffness.

The method of joints is written for the whole truss at once: two equilibrium
equations per joint form a square linear system in the member forces and the
support reactions when the truss is statically determinate. The direct
stiffness method assembles the element stiffness matrices of axial bars,
solves for the joint displacements and recovers the member forces from them;
it also handles indeterminate trusses. The script analyses a six-panel Pratt
truss under five bottom-chord loads with both methods, checks the midspan
deflection with the unit-load method, and solves a cross-braced version that
is six times indeterminate. Small examples show a triangle solved joint by
joint, a truss cut in two for the method of sections, the motion of a frame
without a diagonal, and a wall bracket taken apart into its members.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Polygon

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_PANELS = 6  # number of panels of the Pratt truss
PANEL_WIDTH = 3.0  # m
TRUSS_HEIGHT = 3.0  # m
JOINT_LOAD = 20.0e3  # N, downward at every interior bottom-chord joint
YOUNG_MODULUS = 200.0e9  # Pa, structural steel
MEMBER_AREA = 2.0e-3  # m^2, the same for every member
ZERO_TOL = 1e-6  # N, member forces below this are reported as zero


def pratt_truss(
    n_panels=N_PANELS,
    panel=PANEL_WIDTH,
    height=TRUSS_HEIGHT,
    load=JOINT_LOAD,
    cross_braced=False,
):
    """Return nodes, members, supports and loads of a rectangular Pratt truss.

    Bottom joints are numbered 0..n and top joints n+1..2n+1. The diagonals
    slope down towards midspan, so they are in tension under gravity loads.
    With ``cross_braced=True`` every panel gets the second diagonal as well.
    ``supports`` maps a joint to its restrained directions (x, y): a pin at
    the left end and a roller at the right end.
    """
    n = n_panels
    x = np.arange(n + 1) * panel
    nodes = np.vstack(
        [
            np.column_stack([x, np.zeros(n + 1)]),
            np.column_stack([x, np.full(n + 1, height)]),
        ]
    )

    def top(i):
        return n + 1 + i

    members = []
    members += [(i, i + 1) for i in range(n)]  # bottom chord
    members += [(top(i), top(i + 1)) for i in range(n)]  # top chord
    members += [(i, top(i)) for i in range(n + 1)]  # verticals
    for i in range(n):
        tension_diagonal = (top(i), i + 1) if i < n / 2 else (i, top(i + 1))
        members.append(tension_diagonal)
        if cross_braced:
            other = (i, top(i + 1)) if i < n / 2 else (top(i), i + 1)
            members.append(other)
    members = np.array(members)

    supports = {0: (True, True), n: (False, True)}
    loads = np.zeros_like(nodes)
    loads[1:n, 1] = -load
    return nodes, members, supports, loads


def member_geometry(nodes, members):
    """Return the length and the unit vector (from first to second joint) of each member."""
    delta = nodes[members[:, 1]] - nodes[members[:, 0]]
    length = np.linalg.norm(delta, axis=1)
    return length, delta / length[:, None]


def restrained_dofs(supports):
    """Return the global degree-of-freedom indices (2 * joint + direction) held by supports."""
    dofs = []
    for joint, fixed in sorted(supports.items()):
        dofs += [2 * joint + d for d in range(2) if fixed[d]]
    return np.array(dofs, dtype=int)


def equilibrium_matrix(nodes, members, supports):
    """Assemble the 2j x (m + r) matrix of the joint equilibrium equations.

    Column e holds the unit vectors along member e pointing away from each of
    its joints, so a positive member force is tension. The last r columns put a
    unit reaction on each restrained degree of freedom. The equations read
    ``A @ [N, R] = -P``.
    """
    _, unit = member_geometry(nodes, members)
    dofs = restrained_dofs(supports)
    m, r = len(members), len(dofs)
    matrix = np.zeros((2 * len(nodes), m + r))
    for e, (i, j) in enumerate(members):
        matrix[2 * i : 2 * i + 2, e] = unit[e]
        matrix[2 * j : 2 * j + 2, e] = -unit[e]
    matrix[dofs, m + np.arange(r)] = 1.0
    return matrix


def classify_truss(nodes, members, supports):
    """Return (m + r - 2j, rank deficiency) and a word: determinate, indeterminate or unstable.

    The count m + r - 2j is the degree of indeterminacy when the truss is
    stable. The rank of the equilibrium matrix decides stability: a rank below
    2j means some load cannot be carried (a mechanism or improper supports).
    """
    matrix = equilibrium_matrix(nodes, members, supports)
    rows, cols = matrix.shape
    degree = cols - rows
    deficiency = rows - np.linalg.matrix_rank(matrix)
    if deficiency > 0:
        word = "unstable"
    elif degree == 0:
        word = "determinate"
    else:
        word = "indeterminate"
    return degree, deficiency, word


def method_of_joints(nodes, members, supports, loads):
    """Solve all joint equilibrium equations at once for a determinate truss.

    Returns member forces (N, tension positive) and the reactions on the
    restrained degrees of freedom in the order of ``restrained_dofs``.
    """
    degree, deficiency, word = classify_truss(nodes, members, supports)
    if word != "determinate":
        raise ValueError(
            f"method of joints needs a determinate truss; this one is {word} "
            f"(m + r - 2j = {degree}, rank deficiency {deficiency})"
        )
    matrix = equilibrium_matrix(nodes, members, supports)
    solution = np.linalg.solve(matrix, -loads.ravel())
    m = len(members)
    return solution[:m], solution[m:]


def element_stiffness(unit, length, ea):
    """Return the 4 x 4 global stiffness matrix of an axial bar."""
    cc = np.outer(unit, unit)
    return ea / length * np.block([[cc, -cc], [-cc, cc]])


def direct_stiffness(nodes, members, supports, loads, ea=YOUNG_MODULUS * MEMBER_AREA):
    """Solve K u = P with the support displacements set to zero.

    ``ea`` is the axial rigidity E A in N, a scalar or one value per member.
    Returns joint displacements (j x 2, m), member forces (N, tension
    positive) and reactions in the order of ``restrained_dofs``. Raises
    ``ValueError`` for a mechanism, whose stiffness matrix is singular.
    """
    deficiency = classify_truss(nodes, members, supports)[1]
    if deficiency > 0:
        raise ValueError(
            f"the truss is a mechanism (rank deficiency {deficiency}): "
            "its stiffness matrix is singular"
        )
    length, unit = member_geometry(nodes, members)
    ea = np.broadcast_to(np.asarray(ea, dtype=float), (len(members),))
    ndof = 2 * len(nodes)
    stiffness = np.zeros((ndof, ndof))
    for e, (i, j) in enumerate(members):
        dofs = [2 * i, 2 * i + 1, 2 * j, 2 * j + 1]
        stiffness[np.ix_(dofs, dofs)] += element_stiffness(unit[e], length[e], ea[e])

    fixed = restrained_dofs(supports)
    free = np.setdiff1d(np.arange(ndof), fixed)
    load_vector = loads.ravel()
    u = np.zeros(ndof)
    u[free] = np.linalg.solve(stiffness[np.ix_(free, free)], load_vector[free])

    displacement = u.reshape(-1, 2)
    elongation = np.einsum(
        "ek,ek->e", unit, displacement[members[:, 1]] - displacement[members[:, 0]]
    )
    forces = ea / length * elongation
    reactions = (stiffness @ u - load_vector)[fixed]
    return displacement, forces, reactions


def unit_load_deflection(nodes, members, supports, loads, joint, direction, ea):
    """Displacement of one joint by virtual work: delta = sum N n L / (E A).

    N are the member forces under the real loads and n those under a unit
    load at ``joint`` in ``direction`` (0 = x, 1 = y), both from the method of
    joints. Valid for determinate trusses.
    """
    length, _ = member_geometry(nodes, members)
    real, _ = method_of_joints(nodes, members, supports, loads)
    unit_loads = np.zeros_like(loads)
    unit_loads[joint, direction] = 1.0
    virtual, _ = method_of_joints(nodes, members, supports, unit_loads)
    return np.sum(real * virtual * length / ea)


def triangle_truss(load=12e3):
    """Right triangle A(0, 0), B(0, 3), C(4, 0) m with a horizontal load at B."""
    nodes = np.array([[0.0, 0.0], [0.0, 3.0], [4.0, 0.0]])
    members = np.array([[0, 1], [0, 2], [1, 2]])
    supports = {0: (True, True), 2: (False, True)}
    return nodes, members, supports, np.array([[0, 0], [load, 0], [0, 0]], dtype=float)


def bridge_truss(load=24e3):
    """Four-panel Pratt truss, 4 m panels, 3 m deep, one load at the midspan joint."""
    nodes, members, supports, loads = pratt_truss(4, 4.0, 3.0, 0.0)
    loads[2, 1] = -load
    return nodes, members, supports, loads


def mechanism_motion(nodes, members, supports):
    """Joint motion (unit norm, j x 2) that changes no bar length, or None.

    It is the null vector of the transposed equilibrium matrix, which maps joint
    displacements to bar elongations and support movements.
    """
    _, deficiency, _ = classify_truss(nodes, members, supports)
    if deficiency == 0:
        return None
    _, _, vt = np.linalg.svd(equilibrium_matrix(nodes, members, supports).T)
    return vt[-1].reshape(-1, 2)


def arrow(ax, start, end, color, lw=2.6):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def draw_supports(ax, nodes, supports, size):
    """Draw a triangle for a pin and a triangle on a circle for a roller."""
    for joint, fixed in supports.items():
        x, y = nodes[joint]
        tri = [[x, y], [x - size, y - 1.6 * size], [x + size, y - 1.6 * size]]
        ax.add_patch(Polygon(tri, fc=C.gray, zorder=1))
        if not fixed[0]:
            for dx in (-0.5 * size, 0.5 * size):
                center = (x + dx, y - 1.95 * size)
                ax.add_patch(plt.Circle(center, 0.35 * size, color=C.gray))


def draw_forces(ax, nodes, members, forces, norm, cmap, label_values=True, skip=()):
    """Draw members coloured and width-scaled by axial force; zero-force members dashed."""
    peak = np.max(np.abs(forces))
    for e, (i, j) in enumerate(members):
        if e in skip:
            continue
        xy = nodes[[i, j]]
        zero = abs(forces[e]) < ZERO_TOL * peak + ZERO_TOL
        style = {"color": C.gray, "ls": "--", "lw": 1.3}
        if not zero:
            style = {"color": cmap(norm(forces[e] / 1e3)), "solid_capstyle": "round"}
            style["lw"] = 1.5 + 6.0 * abs(forces[e]) / peak
        ax.plot(*xy.T, **style)
        if label_values:
            ax.text(
                *xy.mean(axis=0),
                "0" if zero else f"{forces[e] / 1e3:+.0f}".replace("-", "−"),
                fontsize=10,
                ha="center",
                va="center",
                bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none"},
                zorder=4,
            )
    ax.plot(*nodes.T, "o", color=C.ink, ms=4, zorder=5)


def draw_loads(ax, nodes, loads, length=1.1):
    """Vertical joint loads as arrows with their size in kN."""
    for joint in np.flatnonzero(loads[:, 1]):
        x, y = nodes[joint]
        arrow(ax, (x, y - 0.1), (x, y - length), C.blue, 1.8)
        text = f"{-loads[joint, 1] / 1e3:.0f} kN"
        ax.text(x + 0.12, y - 0.85 * length, text, color=C.blue, size=10)


def make_figure(nodes, members, supports, loads, forces, reactions, disp, braced):
    """Three panels: member forces, deflected shape, indeterminate cross-braced truss."""
    cmap = plt.get_cmap("RdBu_r")
    vmax = max(np.max(np.abs(forces)), np.max(np.abs(braced[2]))) / 1e3
    norm = Normalize(-vmax, vmax)
    span, height = nodes.max(axis=0)
    fig = plt.figure(figsize=(10.5, 9.4))
    grid = fig.add_gridspec(4, 1, height_ratios=[1.15, 1, 1, 0.07], hspace=0.3)
    axes = [fig.add_subplot(grid[k]) for k in range(3)]

    ax = axes[0]
    draw_forces(ax, nodes, members, forces, norm, cmap)
    draw_supports(ax, nodes, supports, 0.25)
    draw_loads(ax, nodes, loads)
    for x, value in ((-0.8, reactions[1]), (span + 0.8, reactions[2])):
        arrow(ax, (x, -1.6), (x, -0.1), C.orange)
        ax.text(x, -2.1, f"{value / 1e3:.0f} kN", color=C.orange, ha="center", size=11)
    ax.set_title("Member forces in kN: + pulls, − pushes, dashed carries nothing")

    ax = axes[1]
    scale = 40.0
    deformed = nodes + scale * disp
    for e, (i, j) in enumerate(members):
        ax.plot(*nodes[[i, j]].T, color=C.light, lw=1.2)
        ax.plot(
            *deformed[[i, j]].T,
            color=C.gray if abs(forces[e]) < 1 else cmap(norm(forces[e] / 1e3)),
            lw=2.5,
        )
    ax.plot(*deformed.T, "o", color=C.ink, ms=4, zorder=5)
    draw_supports(ax, nodes, supports, 0.25)
    mid = np.argmin(np.abs(nodes[: len(nodes) // 2, 0] - span / 2))
    sag = -1e3 * disp[mid, 1]
    ax.text(span / 2, -1.2, f"midspan sinks {sag:.1f} mm", ha="center")
    ax.set_title(f"Deflected shape, movements magnified {scale:.0f} times")

    ax = axes[2]
    b_nodes, b_members, b_supports, _ = braced[0]
    draw_forces(ax, b_nodes, b_members, braced[2], norm, cmap, label_values=False)
    draw_supports(ax, b_nodes, b_supports, 0.25)
    sag = -1e3 * braced[1][mid, 1]
    ax.text(span / 2, -1.2, f"midspan sinks {sag:.1f} mm", ha="center")
    ax.set_title("Second diagonals added: pairs of diagonals share the shear")
    for k, ax in enumerate(axes):
        low = -2.4 if k == 0 else -1.4
        ax.set(aspect="equal", xlim=(-1.8, span + 1.8), ylim=(low, height + 0.4))
        ax.axis("off")
    bar = fig.add_subplot(grid[3])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, cax=bar, orientation="horizontal").set_label(
        "member force [kN], red tension, blue compression"
    )
    box = bar.get_position()
    bar.set_position([0.3, box.y0, 0.4, box.height])
    return fig


def plot_triangle():
    """A three-bar truss with its forces, and the closed force triangle of joint B."""
    truss = triangle_truss()
    nodes, members, supports, _ = truss
    forces, _ = method_of_joints(*truss)
    norm, cmap = Normalize(-18, 18), plt.get_cmap("RdBu_r")
    fig, (ax, poly) = plt.subplots(1, 2, figsize=(10.5, 4.3), width_ratios=[1.4, 1])
    draw_forces(ax, nodes, members, forces, norm, cmap)
    draw_supports(ax, nodes, supports, 0.22)
    arrow(ax, (-1.7, 3), (-0.08, 3), C.blue)
    ax.text(-1.6, 3.15, "12 kN", color=C.blue)
    arrow(ax, (-0.1, 0), (-1.7, 0), C.orange)
    ax.text(-1.6, 0.15, "12 kN", color=C.orange)
    arrow(ax, (0, -0.55), (0, -1.75), C.orange)
    ax.text(0.15, -1.6, "9 kN", color=C.orange)
    arrow(ax, (4, -1.8), (4, -0.6), C.orange)
    ax.text(4.15, -1.6, "9 kN", color=C.orange)
    for (x, y), dx, dy, name in zip(
        nodes, (0.12, 0.12, 0.2), (0.2, 0.15, 0.1), "ABC", strict=True
    ):
        ax.text(x + dx, y + dy, name)
    ax.set(xlim=(-1.9, 5.1), ylim=(-2.0, 3.6), aspect="equal")
    ax.set_title("Member forces in kN")
    ax.axis("off")

    p = np.array([[0, 0], [12, 0], [0, 9], [0, 0]], dtype=float)
    colors = (C.blue, cmap(norm(-15)), cmap(norm(12)))
    for k, color in enumerate(colors):
        arrow(poly, p[k], p[k + 1], color, 3)
    poly.text(6, -1.0, "load 12", color=C.blue, ha="center")
    poly.text(6.5, 5.1, "BC pushes, 15", color=colors[1])
    poly.text(-0.5, 4.5, "AB pulls\ndown, 9", color=colors[2], ha="right", va="center")
    poly.set(xlim=(-5, 13), ylim=(-1.8, 9.8), aspect="equal")
    poly.set_title("The forces on joint B close")
    poly.axis("off")
    fig.tight_layout()
    return fig


def plot_section():
    """A whole Pratt truss, and its left part cut free with the three cut forces."""
    truss = bridge_truss()
    nodes, members, supports, loads = truss
    forces, _ = method_of_joints(*truss)
    norm, cmap = Normalize(-38, 38), plt.get_cmap("RdBu_r")
    fig, (ax, cut) = plt.subplots(2, 1, figsize=(9, 7), height_ratios=[1, 1.1])
    draw_forces(ax, nodes, members, forces, norm, cmap)
    draw_supports(ax, nodes, supports, 0.3)
    draw_loads(ax, nodes, loads)
    ax.plot([5.2, 5.2], [-0.9, 3.7], color=C.red, ls="--", lw=2)
    ax.text(5.35, 3.45, "cut", color=C.red)
    ax.set_title("Forces in kN under 24 kN at midspan")

    left = [e for e, (i, j) in enumerate(members) if max(nodes[[i, j], 0]) <= 4]
    skip = [e for e in range(len(members)) if e not in left]
    draw_forces(cut, nodes, members, forces, norm, cmap, False, skip)
    cut.plot(*nodes[[2, 3, 4, 7, 8, 9]].T, "o", color="white", ms=7, zorder=6)
    k = 0.085  # m/kN
    cuts = [((4, 3), (8, 3), 5), ((4, 3), (8, 0), None), ((4, 0), (8, 0), 1)]
    labels = [(4.4, 3.2, "32 kN"), (5.7, 1.95, "20 kN"), (5.5, 0.15, "16 kN")]
    for (start, end, _), (x, y, text) in zip(cuts, labels, strict=True):
        ids = [np.flatnonzero((nodes == p).all(axis=1))[0] for p in (start, end)]
        e = np.flatnonzero((np.sort(members, axis=1) == np.sort(ids)).all(axis=1))[0]
        f = forces[e] / 1e3
        d = np.subtract(end, start) / np.hypot(*np.subtract(end, start))
        color = cmap(norm(np.sign(f) * 28))
        p, q = np.array(start), start + d * abs(f) * k
        arrow(cut, *((p, q) if f > 0 else (q, p)), color, 3)
        cut.text(x, y, text, color=color)
    arrow(cut, (0, -0.1 - 12 * k), (0, -0.1), C.orange, 3)
    cut.text(0.2, -0.9, "12 kN", color=C.orange)
    cut.plot(8, 0, "x", color=C.red, ms=10, mew=2.5, zorder=8)
    cut.text(8.2, 0.1, "two lines meet here:\ntake moments about it", color=C.red)
    cut.plot([4, 8], [0, 0], ":", color=C.gray, lw=1.2, zorder=0)
    cut.plot([4, 8], [3, 0], ":", color=C.gray, lw=1.2, zorder=0)
    cut.set_title("Left of the cut: four forces in balance")
    for a in (ax, cut):
        a.set(aspect="equal", xlim=(-0.8, 16.8), ylim=(-1.4, 3.9))
        a.axis("off")
    fig.tight_layout()
    return fig


def plot_mechanism():
    """Four bars that fold, and the same frame held by one diagonal."""
    nodes = np.array([[0, 0], [3, 0], [3, 3], [0, 3]], dtype=float)
    members = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
    supports = {0: (True, True), 1: (False, True)}
    motion = mechanism_motion(nodes, members, supports)
    motion *= np.sign(motion[2, 0]) / np.abs(motion).max()
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.9))
    for ax, braced in zip(axes, (False, True), strict=True):
        bars = np.vstack([members, [[0, 2]]]) if braced else members
        for i, j in bars:
            ax.plot(
                *nodes[[i, j]].T,
                color=C.blue if braced else C.light,
                lw=5,
                solid_capstyle="round",
            )
        if not braced:
            moved = nodes.copy()
            t = np.radians(17)  # the infinitesimal motion carried on as a rotation
            for k in (2, 3):
                moved[k] = nodes[k - 1 if k == 2 else 0] + 3 * np.array(
                    [np.sin(t), np.cos(t)]
                )
                arrow(ax, nodes[k], nodes[k] + 0.85 * motion[k], C.red, 2)
            for i, j in bars:
                ax.plot(*moved[[i, j]].T, color=C.red, lw=2.5)
        ax.plot(*nodes.T, "o", mfc="white", mec=C.ink, ms=8, zorder=5)
        draw_supports(ax, nodes, supports, 0.2)
        ax.set(xlim=(-0.7, 4.6), ylim=(-0.7, 3.5), aspect="equal")
        ax.axis("off")
    axes[0].set_title("Four pinned bars fold")
    axes[1].set_title("One diagonal holds them")
    fig.tight_layout()
    return fig


def plot_bracket():
    """A beam with a strut as built, and its two members drawn apart."""
    fig, (ax, parts) = plt.subplots(1, 2, figsize=(11, 4.4), width_ratios=[1, 1.35])
    k = 0.07  # m/kN
    ax.plot([0, 0], [-2.1, 0.7], color=C.gray, lw=5)
    ax.plot([0, 3], [0, 0], color=C.gray, lw=8, solid_capstyle="round")
    ax.plot([0, 2], [-1.5, 0], color=C.gray, lw=5)
    ax.plot([0, 2, 0], [0, 0, -1.5], "o", mfc="white", mec=C.ink, ms=8, zorder=5)
    arrow(ax, (3, -0.1), (3, -0.1 - 14 * k), C.blue)
    ax.text(2.85, -0.75, "6 kN", color=C.blue, ha="right")
    for x, y, name in ((-0.35, -0.1, "A"), (3, 0.17, "B"), (1.95, 0.2, "C")):
        ax.text(x, y, name)
    ax.text(-0.35, -1.6, "D")
    ax.set(xlim=(-0.5, 3.5), ylim=(-2.2, 0.9), aspect="equal")
    ax.set_title("A beam on a strut")

    drop = np.array([0.0, -1.0])  # the strut is drawn below the beam
    c, d, u = np.array([2.0, 0.0]), np.array([0.0, -1.5]) + drop, np.array([0.8, 0.6])
    parts.plot([0, 3], [0, 0], color=C.light, lw=9, solid_capstyle="round")
    parts.plot(*np.array([d, c + drop]).T, color=C.light, lw=7, solid_capstyle="round")
    arrow(parts, (3, 0), (3, -6 * k), C.blue)
    parts.text(3.1, -0.35, "6 kN", color=C.blue)
    arrow(parts, c - 15 * k * u, c, C.red)
    parts.text(1.08, -0.66, "15 kN", color=C.red, ha="right")
    arrow(parts, c + drop + 15 * k * u, c + drop, C.red)
    parts.text(2.95, -0.75, "15 kN, the same pin", color=C.red)
    arrow(parts, d - 15 * k * u, d, C.orange)
    parts.text(-0.3, -3.1, "15 kN", color=C.orange)
    arrow(parts, (0, 0), (-12 * k, 0), C.orange)
    parts.text(-0.85, 0.15, "12 kN", color=C.orange)
    arrow(parts, (0, 0), (0, -3 * k), C.orange)
    parts.text(-0.08, -0.33, "3 kN", color=C.orange, ha="right")
    parts.set(xlim=(-1.1, 4.9), ylim=(-3.3, 0.6), aspect="equal")
    parts.set_title("Taken apart, the pin force appears twice")
    for a in (ax, parts):
        a.axis("off")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    truss = pratt_truss()
    nodes, members, supports, loads = truss
    ea = YOUNG_MODULUS * MEMBER_AREA
    degree, _, word = classify_truss(*truss[:3])
    print(f"Pratt truss: j = {len(nodes)}, m = {len(members)}, r = 3, {word}")

    forces, reactions = method_of_joints(*truss)
    disp, forces_k, _ = direct_stiffness(*truss, ea=ea)
    print(
        f"reactions (kN): A_x = {reactions[0] / 1e3:.1f}, A_y = {reactions[1] / 1e3:.1f}, "
        f"B_y = {reactions[2] / 1e3:.1f}"
    )
    print(
        f"largest tension {forces.max() / 1e3:.1f} kN, largest compression "
        f"{forces.min() / 1e3:.1f} kN, zero-force members "
        f"{int(np.sum(np.abs(forces) < ZERO_TOL))}"
    )
    print(f"max |N_joints - N_stiffness| = {np.max(np.abs(forces - forces_k)):.2e} N")

    mid = N_PANELS // 2
    delta = unit_load_deflection(*truss, joint=mid, direction=1, ea=ea)
    print(
        f"midspan deflection: stiffness {disp[mid, 1] * 1e3:.3f} mm, "
        f"unit load {delta * 1e3:.3f} mm"
    )

    braced_truss = pratt_truss(cross_braced=True)
    degree_b, _, word_b = classify_truss(*braced_truss[:3])
    disp_b, forces_b, _ = direct_stiffness(*braced_truss, ea=ea)
    print(
        f"cross-braced: m = {len(braced_truss[1])}, {word_b} (degree {degree_b}), "
        f"midspan deflection {disp_b[mid, 1] * 1e3:.3f} mm, "
        f"largest diagonal {np.abs(forces_b[3 * N_PANELS + 1 :]).max() / 1e3:.1f} kN"
    )
    for name, example in (("triangle", triangle_truss()), ("bridge", bridge_truss())):
        n, _ = method_of_joints(*example)
        print(f"{name}: forces (kN) {np.round(n / 1e3 + 0.0, 2)}")

    braced = (braced_truss, disp_b, forces_b)
    figures = {
        "truss_triangle.png": plot_triangle(),
        "truss_mechanism.png": plot_mechanism(),
        "truss_section.png": plot_section(),
        "beam_and_strut.png": plot_bracket(),
        "statics_truss_solver.png": make_figure(
            nodes, members, supports, loads, forces, reactions, disp, braced
        ),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
