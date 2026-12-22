"""Morph the side profile of a car and follow what happens to its mesh.

An illustrative side profile is reshaped by free-form deformation. Six design
parameters are checked for redundancy with a singular value decomposition. A
triangular mesh around the profile is moved along with radial basis functions
until its first cell turns inside out, and the profile is thinned to a limited
number of points, evenly and according to curvature.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RBFInterpolator, splev, splprep
from scipy.spatial import Delaunay
from scipy.special import comb

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

# Corner points of an invented car-like side profile, without wheels [m].
OUTLINE = np.array(
    [
        (0.00, 0.35), (0.02, 0.62), (0.25, 0.78), (1.20, 0.95), (1.45, 1.05),
        (2.05, 1.38), (2.70, 1.43), (3.30, 1.36), (3.95, 1.08), (4.45, 1.02),
        (4.55, 0.80), (4.50, 0.45), (4.05, 0.24), (3.40, 0.18), (1.00, 0.18),
        (0.25, 0.20),
    ]
)  # fmt: skip
N_PROFILE = 400  # points on the fine profile
LATTICE = (6, 3)  # Bernstein degrees of the lattice in x and y
BOX = np.array([[-0.1, 0.1], [4.7, 1.5]])  # lattice corners [m]
DOMAIN = np.array([[-2.0, 0.0], [7.0, 3.0]])  # meshed region [m]
N_MESH_PROFILE = 90  # mesh points on the profile
ROOF_RAISES = np.linspace(0, 1.0, 26)  # raising of the roof control points [m]
POINT_COUNTS = np.array([12, 20, 32, 50, 80, 130, 200])

# Name -> list of (lattice column, lattice row, dx, dy) for a unit parameter [m].
PARAMETERS = {
    "roof height": [(i, 3, 0.0, 1.0) for i in (2, 3, 4)],
    "rear roof drop": [(4, 3, 0.0, -1.0), (5, 3, 0.0, -1.0)],
    "tail length": [(5, j, 0.5, 0.0) for j in range(4)]
    + [(6, j, 1.0, 0.0) for j in range(4)],
    "bonnet height": [(1, 2, 0.0, 1.0), (1, 3, 0.0, 1.0)],
    "floor rise at rear": [(5, 0, 0.0, 1.0), (6, 0, 0.0, 1.0)],
    "screen position": [(2, 3, 1.0, 0.0), (2, 2, 1.0, 0.0)],
}


def profile(n=N_PROFILE):
    """Closed smooth curve near the corner points, shape (n, 2)."""
    points = np.vstack([OUTLINE, OUTLINE[:1]])
    spline, _ = splprep(points.T, s=0.004, per=True, k=3)
    return np.array(splev(np.linspace(0, 1, n, endpoint=False), spline)).T


def lattice_weights(points, box=BOX, degrees=LATTICE):
    """Bernstein weights of every control point, shape (points, (l+1)(m+1))."""
    s = (points - box[0]) / (box[1] - box[0])
    weights = []
    for axis, degree in enumerate(degrees):
        k = np.arange(degree + 1)
        u = np.clip(s[:, axis, None], 0, 1)
        weights.append(comb(degree, k) * u**k * (1 - u) ** (degree - k))
    return np.einsum("ai,aj->aij", *weights).reshape(len(points), -1)


def control_shifts(parameter, amount):
    """Shifts of the control points, shape ((l+1)(m+1), 2)."""
    shifts = np.zeros((LATTICE[0] + 1, LATTICE[1] + 1, 2))
    for i, j, dx, dy in PARAMETERS[parameter]:
        shifts[i, j] += amount * np.array([dx, dy])
    return shifts.reshape(-1, 2)


def morph(points, parameter, amount):
    """Free-form deformation of points inside the lattice box."""
    return points + lattice_weights(points) @ control_shifts(parameter, amount)


def normals(points):
    """Outward unit normals and point spacings of a closed clockwise curve."""
    tangent = np.roll(points, -1, axis=0) - np.roll(points, 1, axis=0)
    length = np.linalg.norm(tangent, axis=1)
    return np.column_stack([-tangent[:, 1], tangent[:, 0]]) / length[
        :, None
    ], length / 2


def parameter_directions(points):
    """Normal displacement of the profile per unit of each parameter.

    Each column is scaled to unit RMS over the surface. A movement along the
    surface changes no shape, so only the normal part is kept.
    """
    normal, spacing = normals(points)
    weight = np.sqrt(spacing / spacing.sum())
    columns = []
    for name in PARAMETERS:
        shift = morph(points, name, 1.0) - points
        column = weight * np.sum(shift * normal, axis=1)
        columns.append(column / np.linalg.norm(column))
    return np.array(columns).T


def build_mesh(seed=0):
    """Points, triangles and number of profile points of a mesh around the car."""
    fine = profile(4000)
    length = np.r_[0, np.cumsum(np.linalg.norm(np.diff(fine, axis=0), axis=1))]
    pick = np.searchsorted(length, np.linspace(0, length[-1], N_MESH_PROFILE, False))
    body = fine[np.minimum(pick, len(fine) - 1)]
    normal, _ = normals(body)
    layers = [body]
    for distance in (0.07, 0.16, 0.28):
        layers.append(body + distance * normal)
    rng = np.random.default_rng(seed)
    spacing = 0.24
    gx, gy = np.meshgrid(
        np.linspace(*DOMAIN[:, 0], round(9 / spacing) + 1),
        np.linspace(*DOMAIN[:, 1], round(3 / spacing) + 1),
    )
    grid = np.column_stack([gx.ravel(), gy.ravel()])
    border = np.any((grid == DOMAIN[0]) | (grid == DOMAIN[1]), axis=1)
    grid[~border] += rng.uniform(-0.04, 0.04, (np.sum(~border), 2))
    near = np.min(np.linalg.norm(grid[:, None] - body[None], axis=-1), axis=1) < 0.36
    grid = grid[border | ~(near | inside(grid, body))]
    points = [body]
    for layer in layers[1:]:
        others = np.vstack(points)
        gap = np.min(np.linalg.norm(layer[:, None] - others[None], axis=-1), axis=1)
        ok = (gap > 0.045) & ~inside(layer, body)
        ok &= np.all((layer > DOMAIN[0] + 0.03) & (layer < DOMAIN[1]), axis=1)
        points.append(layer[ok])
    points = np.vstack([*points, grid])
    triangles = Delaunay(points).simplices
    centres = points[triangles].mean(axis=1)
    return points, triangles[~inside(centres, body)], len(body)


def inside(points, polygon):
    """Even-odd test: is each point inside the closed polygon?"""
    x, y = points.T
    a, b = polygon, np.roll(polygon, -1, axis=0)
    crosses = (a[:, 1] > y[:, None]) != (b[:, 1] > y[:, None])
    with np.errstate(divide="ignore", invalid="ignore"):
        x_cross = a[:, 0] + (y[:, None] - a[:, 1]) * (b[:, 0] - a[:, 0]) / (
            b[:, 1] - a[:, 1]
        )
    return np.sum(crosses & (x[:, None] < x_cross), axis=1) % 2 == 1


def quality(points, triangles):
    """4 sqrt(3) area / sum of squared sides: 1 equilateral, < 0 inverted."""
    a, b, c = (points[triangles[:, k]] for k in range(3))
    u, v = b - a, c - a
    area = 0.5 * (u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    sides = sum(np.sum(e**2, axis=1) for e in (u, v, c - b))
    return 4 * np.sqrt(3) * area / sides


def move_mesh(points, n_body, shift, interior=True):
    """Move the profile points by shift; carry the rest with an RBF interpolant.

    The outer boundary stays where it is. With interior=False only the profile
    points move.
    """
    if not interior:
        moved = points.copy()
        moved[:n_body] += shift
        return moved
    border = np.any((points == DOMAIN[0]) | (points == DOMAIN[1]), axis=1)
    centres = np.vstack([points[:n_body], points[border]])
    values = np.vstack([shift, np.zeros((border.sum(), 2))])
    rbf = RBFInterpolator(centres, values, kernel="thin_plate_spline")
    moved = points + rbf(points)
    moved[border] = points[border]
    return moved


def morph_quality(raises=ROOF_RAISES):
    """Lowest cell quality for each raised roof, without and with mesh motion."""
    points, triangles, n_body = build_mesh()
    rows = []
    for raise_ in raises:
        shift = morph(points[:n_body], "roof height", raise_) - points[:n_body]
        rows.append(
            [
                quality(move_mesh(points, n_body, shift, flag), triangles).min()
                for flag in (False, True)
            ]
        )
    return np.array(rows)


def deviation(fine, index):
    """Largest distance from the fine curve to the polygon through fine[index]."""
    corners = fine[index]
    ends = np.roll(corners, -1, axis=0)
    segment = ends - corners
    rel = fine[:, None] - corners[None]
    t = np.clip(np.sum(rel * segment, axis=-1) / np.sum(segment**2, axis=1), 0, 1)
    distance = np.linalg.norm(rel - t[..., None] * segment, axis=-1)
    return distance.min(axis=1).max()


def thin_out(fine, count, by_curvature):
    """Indices of count points, spaced evenly in arc length or by curvature.

    A chord s across a curve of radius R leaves a gap s^2 / (8 R). Equal gaps need
    a point density proportional to sqrt(curvature).
    """
    step = np.roll(fine, -1, axis=0) - fine
    length = np.linalg.norm(step, axis=1)
    density = np.ones(len(fine))
    if by_curvature:
        angle = np.unwrap(np.arctan2(step[:, 1], step[:, 0]))
        curvature = np.abs(np.gradient(angle)) / length
        density = np.sqrt(np.maximum(curvature, 0.02))
    total = np.r_[0, np.cumsum(density * length)]
    targets = np.linspace(0, total[-1], count, endpoint=False)
    return np.unique(np.searchsorted(total, targets))


def thinning_study(counts=POINT_COUNTS):
    """Largest deviation [m] for even and curvature-based spacing."""
    fine = profile(3000)
    return np.array(
        [
            [deviation(fine, thin_out(fine, n, flag)) for flag in (False, True)]
            for n in counts
        ]
    )


def plot_parameters():
    fig = plt.figure(figsize=(13.5, 8.4), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15])
    base = profile()
    closed = np.vstack([base, base[:1]])
    ax = fig.add_subplot(gs[0, :])
    ax.plot(*closed.T, color=C.gray, lw=3, alpha=0.6, label="invented baseline")
    amount = 0.25
    moved = morph(closed, "rear roof drop", amount)
    ax.plot(*moved.T, color=C.blue, label="rear roof points lowered by 0.25 m")
    i, j = np.meshgrid(np.arange(7) / 6, np.arange(4) / 3, indexing="ij")
    grid = BOX[0] + np.column_stack([i.ravel(), j.ravel()]) * (BOX[1] - BOX[0])
    shifted = grid + control_shifts("rear roof drop", amount)
    ax.plot(*shifted.T, "o", ms=6, color=C.orange, label="control points")
    for a, b in zip(grid, shifted):
        if np.any(a != b):
            ax.annotate(
                "", b, a, arrowprops={"arrowstyle": "-|>", "color": C.orange, "lw": 1.5}
            )
    ax.set(
        aspect="equal",
        xlabel="$x$ [m]",
        ylabel="$z$ [m]",
        title="Two control points reshape the whole rear",
        ylim=(0, 1.65),
        xlim=(-0.3, 7.4),
    )
    ax.grid(False)
    ax.legend(loc="center right")

    directions = parameter_directions(base)
    cosines = directions.T @ directions
    ax = fig.add_subplot(gs[1, 0])
    im = ax.imshow(cosines, cmap="RdBu_r", vmin=-1, vmax=1)
    for (r, c), value in np.ndenumerate(cosines):
        ax.text(
            c, r, f"{value:.2f}", ha="center", va="center", fontsize=10,
            color="w" if abs(value) > 0.6 else C.ink,
        )  # fmt: skip
    ax.set_xticks(range(6), range(1, 7))
    ax.set_yticks(range(6), [f"{k}  {n}" for k, n in enumerate(PARAMETERS, 1)])
    ax.set_title("Some parameters do nearly the same thing")
    ax.grid(False)
    fig.colorbar(im, ax=ax, label="cosine of the angle")
    ax = fig.add_subplot(gs[1, 1])
    values = np.linalg.svd(directions, compute_uv=False)
    ax.bar(range(1, 7), values, 0.6, color=C.blue)
    ax.set(
        xlabel="combination of parameters",
        ylabel="size of the shape change (singular value)",
        title="The last combination hardly changes the car",
    )
    ax.grid(axis="x", visible=False)
    return fig


def plot_mesh(rows):
    points, triangles, n_body = build_mesh()
    fig = plt.figure(figsize=(13.5, 8.2), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1])
    raise_ = 0.3
    shift = morph(points[:n_body], "roof height", raise_) - points[:n_body]
    axes = []
    for k, (flag, title) in enumerate(
        [(False, "Only the surface moved"), (True, "Mesh carried along by an RBF")]
    ):
        moved = move_mesh(points, n_body, shift, flag)
        q = quality(moved, triangles)
        ax = fig.add_subplot(gs[0, k])
        im = ax.tripcolor(
            *moved.T, triangles, q, cmap=BLUES.reversed(), vmin=0, vmax=1,
            edgecolors="w", linewidth=0.3,
        )  # fmt: skip
        bad = q <= 0
        if bad.any():
            ax.tripcolor(
                *moved.T,
                triangles[bad],
                np.ones(bad.sum()),
                cmap="autumn",
                vmin=1,
                vmax=2,
            )
        ax.set(
            xlim=(1.0, 4.6),
            ylim=(0.6, 2.4),
            aspect="equal",
            xlabel="$x$ [m]",
            title=f"{title}: {bad.sum()} inverted",
        )
        ax.grid(False)
        axes.append(ax)
    axes[0].set_ylabel("$z$ [m]")
    fig.colorbar(im, ax=axes, label="cell quality", shrink=0.9)

    ax = fig.add_subplot(gs[1, 0])
    ax.plot(
        ROOF_RAISES, rows[:, 0], "o-", ms=4, color=C.red, label="only the surface moved"
    )
    ax.plot(
        ROOF_RAISES, rows[:, 1], "o-", ms=4, color=C.blue, label="mesh carried along"
    )
    ax.axhline(0, color=C.gray, lw=1)
    ax.set(
        xlabel="raising of the roof control points [m]",
        ylabel="quality of the worst cell",
        title="Below zero a cell is inside out",
    )
    ax.legend(loc="center right")
    ax = fig.add_subplot(gs[1, 1])
    table = 1000 * thinning_study()
    ax.loglog(POINT_COUNTS, table[:, 0], "o-", color=C.orange, label="evenly spaced")
    ax.loglog(
        POINT_COUNTS, table[:, 1], "o-", color=C.blue, label="denser where curved"
    )
    ax.set(
        xlabel="points kept on the profile",
        ylabel="largest deviation [mm]",
        title="Where the points are kept matters",
    )
    ax.set_xticks([12, 20, 50, 100, 200], ["12", "20", "50", "100", "200"])
    ax.minorticks_off()
    ax.legend(loc="upper right")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    base = profile()
    directions = parameter_directions(base)
    values = np.linalg.svd(directions, compute_uv=False)
    print("cosines between the parameters:")
    print(np.array2string(directions.T @ directions, precision=2, suppress_small=True))
    print("singular values:", np.round(values, 3))
    moved = morph(base, "rear roof drop", 0.25)
    print(f"largest surface shift for 0.25 m: {np.abs(moved - base).max():.3f} m")
    points, triangles, n_body = build_mesh()
    shift = morph(points[:n_body], "roof height", 0.3) - points[:n_body]
    print(f"largest surface shift for a roof raise of 0.3 m: {shift.max():.3f} m")
    for flag in (False, True):
        q = quality(move_mesh(points, n_body, shift, flag), triangles)
        print(f"  mesh carried along {flag}: {np.sum(q <= 0)} inverted cells")
    start = quality(points, triangles)
    print(
        f"mesh: {len(points)} points, {len(triangles)} cells, worst {start.min():.3f}"
    )
    rows = morph_quality()
    for raise_, (still, carried) in zip(ROOF_RAISES, rows):
        print(
            f"raise {raise_:.2f} m: worst quality {still:6.3f} fixed, {carried:6.3f} carried"
        )
    for n, (even, curved) in zip(POINT_COUNTS, 1000 * thinning_study()):
        print(
            f"{n:4d} points: deviation {even:6.1f} mm even, {curved:6.1f} mm by curvature"
        )
    use_note_style()
    figures = {
        "profile_parameters.png": plot_parameters(),
        "mesh_under_morphing.png": plot_mesh(rows),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
