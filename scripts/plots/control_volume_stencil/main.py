"""Finite-volume cells and faces: the notation, and diffusion on meshes that are not orthogonal.

Panel (a) draws a 1D cell-centred grid with the nodes W, P, E, the faces w
and e, the cell width and the node-to-node distances. Panel (b) draws two
polygonal cells that share one face: the owner P, the neighbour N, the face
centre f, the face area vector S_f, the vector d between the centroids and the
over-relaxed split S_f = Delta + k used for the non-orthogonal correction of
the diffusion flux, together with the point f' where d crosses the face, whose
distance from f measures the skewness. The geometry in (b) is computed, not
sketched: the centroids are the polygon centroids and Delta, k follow from
the formulas printed by the script.

A second figure solves Poisson's equation on sheared meshes, with and without
the non-orthogonal correction, and counts the corrector iterations that the
three usual splits of S_f need as the shear increases.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
from scipy.sparse.linalg import splu

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# 1D grid: cell width (arbitrary length units) and the cells drawn.
DX = 2.0
CELL_LABELS = ("WW", "W", "P", "E", "EE")

# 2D cells (arbitrary length units, unit depth). The shared face is the
# segment FACE_A -> FACE_B; it belongs to both polygons.
FACE_A = (-0.1, -2.2)
FACE_B = (0.6, 1.0)
OWNER = ((-1.8, -2.1), FACE_A, FACE_B, (-1.1, 1.0), (-2.4, -0.3))
NEIGHBOUR = (FACE_A, (1.9, -1.5), (2.9, 0.6), (2.1, 2.0), FACE_B)

BLUE, ORANGE, GREEN, RED, PURPLE = C.blue, C.orange, C.aqua, C.red, C.violet
OWNER_FILL, NEIGHBOUR_FILL = "#dcebfb", "#fdeadf"


def polygon_centroid(vertices):
    """Area-weighted centroid of a simple polygon (shoelace formula)."""
    v = np.asarray(vertices, dtype=float)
    x, y = v[:, 0], v[:, 1]
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cross = x * yn - xn * y
    area = 0.5 * cross.sum()
    cx = ((x + xn) * cross).sum() / (6.0 * area)
    cy = ((y + yn) * cross).sum() / (6.0 * area)
    return np.array([cx, cy]), abs(area)


def split_face_vector(s_f, d, approach="over-relaxed"):
    """Split S_f = Delta + k with Delta parallel to d (Jasak 1996).

    "minimum" makes k as short as possible, "orthogonal" keeps |Delta| = |S_f|,
    and "over-relaxed" makes k perpendicular to S_f.
    """
    s_f, d = np.asarray(s_f, dtype=float), np.asarray(d, dtype=float)
    if approach == "minimum":
        delta = d * np.dot(d, s_f) / np.dot(d, d)
    elif approach == "orthogonal":
        delta = d * np.linalg.norm(s_f) / np.linalg.norm(d)
    elif approach == "over-relaxed":
        delta = d * np.dot(s_f, s_f) / np.dot(d, s_f)
    else:
        raise ValueError(f"unknown approach: {approach}")
    return delta, s_f - delta


def face_geometry():
    """Centroids, face vectors and the over-relaxed split for panel (b)."""
    a, b = np.array(FACE_A), np.array(FACE_B)
    x_p, area_p = polygon_centroid(OWNER)
    x_n, area_n = polygon_centroid(NEIGHBOUR)
    x_f = 0.5 * (a + b)
    t = b - a
    s_f = np.array([t[1], -t[0]])  # length |S_f| = face length (unit depth)
    if np.dot(s_f, x_n - x_p) < 0:
        s_f = -s_f  # point from owner to neighbour
    d = x_n - x_p
    delta, k = split_face_vector(s_f, d)
    # Point where the line P -> N crosses the face: x_P + lam d on the face.
    lam = np.dot(x_f - x_p, s_f) / np.dot(d, s_f)
    x_fp = x_p + lam * d
    angle = np.degrees(
        np.arccos(np.dot(d, s_f) / (np.linalg.norm(d) * np.linalg.norm(s_f)))
    )
    return {
        "x_p": x_p,
        "x_n": x_n,
        "x_f": x_f,
        "s_f": s_f,
        "d": d,
        "delta": delta,
        "k": k,
        "x_fp": x_fp,
        "weight": lam,
        "angle": angle,
        "areas": (area_p, area_n),
    }


def exact_field(x):
    """Smooth test solution on the sheared domain; -laplacian = 2 pi^2 phi."""
    return np.sin(np.pi * x[..., 0]) * np.sin(np.pi * x[..., 1])


def sheared_mesh(n, angle):
    """n x n parallelogram cells: a unit square sheared by `angle` degrees.

    Returns the centroids and the faces as (owner, neighbour, S_f, x_f), with
    neighbour = -1 on the boundary. S_f makes the given angle with d on every face.
    """
    h, slope = 1.0 / n, np.tan(np.radians(angle))
    shift = np.array([[1.0, 0.0], [slope, 1.0]])  # rows: images of e_x and e_y
    ij = np.stack(np.meshgrid(np.arange(n), np.arange(n), indexing="ij"), axis=-1)
    centres = ((ij + 0.5) * h).reshape(-1, 2) @ shift
    s_side = np.array([h, -h * slope])  # normal to the slanted faces, in +x
    s_top = np.array([0.0, h])
    faces = []
    for i in range(n + 1):
        for j in range(n):
            for s_f, step, position in (
                (s_side, n, np.array([i, j + 0.5]) * h),
                (s_top, 1, np.array([j + 0.5, i]) * h),
            ):
                after = i * n + j if step == n else j * n + i
                before = after - step
                x_f = position @ shift
                if i == 0:
                    faces.append((after, -1, -s_f, x_f))
                elif i == n:
                    faces.append((before, -1, s_f, x_f))
                else:
                    faces.append((before, after, s_f, x_f))
    return centres, faces


def solve_sheared(n, angle, approach="over-relaxed", correct=True, tol=1e-8):
    """Solve -laplacian(phi) = 2 pi^2 phi_exact with Dirichlet values.

    The part along d is implicit; k . grad(phi) is added from the previous
    iterate, with Green-Gauss gradients. Returns the largest error at the
    centroids and the number of corrector iterations (None if they diverge).
    """
    centres, faces = sheared_mesh(n, angle)
    cells = n * n
    volume = 1.0 / cells
    owner = np.array([f[0] for f in faces])
    neighbour = np.array([f[1] for f in faces])
    s_f = np.array([f[2] for f in faces])
    x_f = np.array([f[3] for f in faces])
    inner = neighbour >= 0
    d = np.where(inner[:, None], centres[neighbour], x_f) - centres[owner]
    split = [split_face_vector(a, b, approach) for a, b in zip(s_f, d)]
    delta, k = (np.array(part) for part in zip(*split))
    g = np.linalg.norm(delta, axis=1) / np.linalg.norm(d, axis=1)
    phi_b = exact_field(x_f)
    o, nb, gi = owner[inner], neighbour[inner], g[inner]
    rows = np.concatenate([o, nb, o, nb, owner[~inner]])
    cols = np.concatenate([o, nb, nb, o, owner[~inner]])
    data = np.concatenate([gi, gi, -gi, -gi, g[~inner]])
    lu = splu(sp.csc_matrix((data, (rows, cols)), shape=(cells, cells)))
    rhs = 2 * np.pi**2 * exact_field(centres) * volume
    np.add.at(rhs, owner[~inner], g[~inner] * phi_b[~inner])
    phi = lu.solve(rhs)
    exact = exact_field(centres)
    if not correct:
        return np.abs(phi - exact).max(), 0
    for iteration in range(1, 500):
        face = np.where(inner, 0.5 * (phi[owner] + phi[neighbour]), phi_b)
        grad = np.zeros((cells, 2))
        np.add.at(grad, owner, face[:, None] * s_f)
        np.add.at(grad, nb, -face[inner][:, None] * s_f[inner])
        grad /= volume
        both = 0.5 * (grad[owner] + grad[neighbour])
        grad_f = np.where(inner[:, None], both, grad[owner])
        flux = np.sum(k * grad_f, axis=1)  # explicit flux out of the owner
        b = rhs.copy()
        np.add.at(b, owner, flux)
        np.add.at(b, nb, -flux[inner])
        new = lu.solve(b)
        change = np.abs(new - phi).max()
        phi = new
        if change < tol:
            return np.abs(phi - exact).max(), iteration
        if change > 1e3:
            break
    return np.abs(phi - exact).max(), None


def _arrow(ax, start, end, color, width=2.0, style="-|>", scale=18, ls="-"):
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle=style,
            mutation_scale=scale,
            color=color,
            linewidth=width,
            linestyle=ls,
            shrinkA=0,
            shrinkB=0,
        )
    )


def _dimension(ax, x0, x1, y, text, color="k"):
    ax.annotate(
        "",
        xy=(x1, y),
        xytext=(x0, y),
        arrowprops={"arrowstyle": "<->", "color": color, "linewidth": 1.3},
    )
    ax.text(
        0.5 * (x0 + x1),
        y + 0.12,
        text,
        ha="center",
        va="bottom",
        fontsize=12,
        color=color,
    )


def draw_1d(ax):
    n = len(CELL_LABELS)
    x0 = -0.5 * n * DX
    for i, label in enumerate(CELL_LABELS):
        left = x0 + i * DX
        is_p = label == "P"
        ax.add_patch(
            Rectangle(
                (left, -0.6),
                DX,
                1.2,
                facecolor=OWNER_FILL if is_p else "white",
                edgecolor="k",
                linewidth=1.5,
            )
        )
        xc = left + 0.5 * DX
        ax.plot(xc, 0.0, "o", color="k", markersize=8)
        ax.text(
            xc,
            0.18,
            label,
            ha="center",
            va="bottom",
            fontsize=13,
            fontweight="bold" if is_p else "normal",
        )
    # Faces w and e of cell P.
    xw, xe = -0.5 * DX, 0.5 * DX
    for xface, name in ((xw, "w"), (xe, "e")):
        ax.plot([xface, xface], [-0.6, 0.6], color=RED, linewidth=3)
        ax.text(xface, -0.75, name, ha="center", va="top", fontsize=13, color=RED)
    # Fluxes through the faces.
    _arrow(ax, (xw - 0.7, -0.3), (xw + 0.7, -0.3), ORANGE, width=2.0)
    ax.text(xw + 0.75, -0.3, r"$J_w$", va="center", fontsize=12, color=ORANGE)
    _arrow(ax, (xe - 0.7, -0.3), (xe + 0.7, -0.3), ORANGE, width=2.0)
    ax.text(xe + 0.75, -0.3, r"$J_e$", va="center", fontsize=12, color=ORANGE)
    # Distances.
    _dimension(ax, xw, xe, 0.95, r"$\Delta x = \delta x_{we}$")
    _dimension(ax, -DX, 0.0, -1.35, r"$\delta x_{WP}$", color=BLUE)
    _dimension(ax, 0.0, DX, -1.35, r"$\delta x_{PE}$", color=BLUE)
    _dimension(ax, xw, 0.0, 1.6, r"$\delta x_{wP}$", color=GREEN)
    _dimension(ax, 0.0, xe, 1.6, r"$\delta x_{Pe}$", color=GREEN)
    ax.text(
        0.0,
        -2.1,
        r"$J_e - J_w = \bar{S}\,\Delta x$, with $J = \rho u \phi - \Gamma\, d\phi/dx$ on each face",
        ha="center",
        fontsize=12,
    )
    ax.set_xlim(x0 - 0.2, -x0 + 0.2)
    ax.set_ylim(-2.4, 2.1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(a) 1D cell-centred grid around node P", fontsize=13)


def _label(ax, point, text, offset, color="k", **kwargs):
    ax.text(
        point[0] + offset[0],
        point[1] + offset[1],
        text,
        fontsize=13,
        color=color,
        ha="center",
        va="center",
        **kwargs,
    )


def draw_2d(ax, g):
    ax.add_patch(
        Polygon(OWNER, closed=True, facecolor=OWNER_FILL, edgecolor="k", linewidth=1.5)
    )
    ax.add_patch(
        Polygon(
            NEIGHBOUR,
            closed=True,
            facecolor=NEIGHBOUR_FILL,
            edgecolor="k",
            linewidth=1.5,
        )
    )
    a, b = np.array(FACE_A), np.array(FACE_B)
    ax.plot([a[0], b[0]], [a[1], b[1]], color=RED, linewidth=3.5)
    _label(ax, b, "face f", (-0.45, 0.2), color=RED)
    x_p, x_n, x_f, x_fp = g["x_p"], g["x_n"], g["x_f"], g["x_fp"]
    ax.plot(*x_p, "ko", markersize=8)
    ax.plot(*x_n, "ko", markersize=8)
    _label(ax, x_p, "P (owner)", (-0.1, -0.35))
    _label(ax, x_n, "N (neighbour)", (0.2, 0.35))
    # d from P to N.
    _arrow(ax, x_p, x_n, "k", width=1.6, ls="--")
    _label(ax, x_p + 0.25 * g["d"], r"$\mathbf{d}$", (-0.05, 0.25))
    # Face centre, the point f' where d crosses the face, and m = f - f'.
    ax.plot(*x_f, "s", color=RED, markersize=8, zorder=5)
    _label(ax, x_f, r"$\mathbf{x}_f$", (-0.35, -0.1), color=RED)
    ax.plot(*x_fp, "D", color=PURPLE, markersize=7, zorder=5)
    _label(ax, x_fp, r"$\mathbf{x}_{f'}$", (-0.38, 0.12), color=PURPLE)
    _arrow(ax, x_fp, x_f, PURPLE, width=1.5, scale=12)
    _label(ax, 0.5 * (x_fp + x_f), r"$\mathbf{m}$", (-0.25, -0.05), color=PURPLE)
    # Face area vector and its over-relaxed split, drawn from x_f.
    s, delta = g["s_f"], g["delta"]
    scale = 0.5  # drawing scale for the vectors
    tip, tip_d = x_f + scale * s, x_f + scale * delta
    _arrow(ax, x_f, tip, BLUE, width=2.5)
    _label(ax, tip, r"$\mathbf{S}_f$", (-0.1, -0.25), color=BLUE)
    _arrow(ax, x_f, tip_d, GREEN, width=2.5)
    _label(ax, tip_d, r"$\boldsymbol{\Delta}$", (0.2, 0.15), color=GREEN)
    _arrow(ax, tip_d, tip, ORANGE, width=2.5)
    _label(ax, 0.5 * (tip_d + tip), r"$\mathbf{k}$", (0.22, 0.0), color=ORANGE)
    ax.text(
        3.4,
        0.2,
        r"$\mathbf{d} = \mathbf{x}_N - \mathbf{x}_P$"
        "\n"
        r"$\mathbf{S}_f = \boldsymbol{\Delta} + \mathbf{k}$"
        "\n"
        r"$\boldsymbol{\Delta} = \mathbf{d}\,"
        r"\frac{\mathbf{S}_f\cdot\mathbf{S}_f}{\mathbf{d}\cdot\mathbf{S}_f}$"
        "\n"
        r"$\mathbf{m} = \mathbf{x}_f - \mathbf{x}_{f'}$"
        "\n"
        f"angle(d, S_f) = {g['angle']:.0f}" + r"$^\circ$",
        ha="left",
        va="center",
        fontsize=12,
        linespacing=1.8,
    )
    ax.set_xlim(-2.6, 5.6)
    ax.set_ylim(-2.5, 2.2)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(b) Two unstructured cells sharing face f", fontsize=13)


def make_figure(g):
    fig, axes = plt.subplots(
        2, 1, figsize=(11, 9.5), gridspec_kw={"height_ratios": [0.8, 1.0]}
    )
    draw_1d(axes[0])
    draw_2d(axes[1], g)
    fig.tight_layout()
    return fig


def make_sheared_figure(angle=45):
    """A sheared mesh, the error with and without correction, iteration counts."""
    ratios = {"width_ratios": [1.35, 1, 1]}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8), gridspec_kw=ratios)
    ax = axes[0]
    n, slope = 6, np.tan(np.radians(angle))
    for i in range(n + 1):
        ax.plot([i / n, i / n + slope], [0, 1], color=C.gray, lw=1)
        ax.plot([i / n * slope, 1 + i / n * slope], [i / n, i / n], color=C.gray, lw=1)
    centres, _ = sheared_mesh(n, angle)
    ax.plot(*centres.T, "o", color=C.ink, ms=3)
    p, q = centres[2 * n + 2], centres[3 * n + 2]
    _arrow(ax, p, q, C.ink, width=1.8, scale=12)
    s_f = np.array([1.0, -slope]) * 1.0 / n
    _arrow(ax, 0.5 * (p + q), 0.5 * (p + q) + s_f, C.blue, width=2.2, scale=12)
    ax.text(*(q + [0.03, 0.03]), r"$\mathbf{d}$", size=14)
    tip = 0.5 * (p + q) + s_f
    ax.text(*(tip + [0.03, -0.06]), r"$\mathbf{S}_f$", size=14, color=C.blue)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(f"Cells sheared by {angle}°")

    ax = axes[1]
    n_values = np.array([8, 16, 32, 64])
    for correct, color, marker, label in (
        (False, C.red, "^-", "without correction"),
        (True, C.blue, "o-", "with correction"),
    ):
        errors = [solve_sheared(n, angle, correct=correct)[0] for n in n_values]
        ax.loglog(1 / n_values, errors, marker, color=color, label=label)
    ax.set(
        xlabel="cell size h [-]",
        ylabel="largest error [-]",
        title="Refining does not remove the error",
    )
    ax.set_xticks(1 / n_values, [f"1/{n}" for n in n_values])
    ax.minorticks_off()
    ax.legend(loc="lower right")

    ax = axes[2]
    angles = np.arange(5, 76, 5)
    for approach, color, marker in (
        ("minimum", C.orange, "o-"),
        ("orthogonal", C.aqua, "s-"),
        ("over-relaxed", C.blue, "^-"),
    ):
        counts = [solve_sheared(16, a, approach)[1] for a in angles]
        ok = np.array([c is not None for c in counts])
        good = [c for c in counts if c is not None]
        ax.semilogy(angles[ok], good, marker, color=color, label=approach)
        if not ok.all():
            ax.plot(angles[ok][-1], good[-1], "x", color=C.red, ms=14, mew=2.5)
    ax.set(
        xlabel="non-orthogonality angle [°]",
        ylabel="corrector iterations [-]",
        title="Only one split survives steep angles",
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    g = face_geometry()
    print(
        f"x_P = {g['x_p'].round(3)}, x_N = {g['x_n'].round(3)}, x_f = {g['x_f'].round(3)}"
    )
    print(f"S_f = {g['s_f'].round(3)}, |S_f| = {np.linalg.norm(g['s_f']):.3f}")
    print(f"d = {g['d'].round(3)}, angle(d, S_f) = {g['angle']:.1f} deg")
    print(
        f"Delta = {g['delta'].round(3)}, k = {g['k'].round(3)}, k . S_f = {np.dot(g['k'], g['s_f']):.2e}"
    )
    print(
        f"f' = {g['x_fp'].round(3)}, |m| = |f - f'| = {np.linalg.norm(g['x_f'] - g['x_fp']):.3f}"
    )
    print("Largest error on cells sheared by 45 degrees (without, with correction):")
    for n in (8, 16, 32, 64):
        plain = solve_sheared(n, 45, correct=False)[0]
        print(f"  {n:2d} x {n:2d}: {plain:.4f}, {solve_sheared(n, 45)[0]:.4f}")
    finish_figures(
        {
            "control_volume_stencil.png": make_figure(g),
            "control_volume_sheared_mesh.png": make_sheared_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
