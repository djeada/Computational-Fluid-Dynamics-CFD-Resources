"""Show one airfoil in the four input representations used by neural surrogates.

A NACA 2412 section (with the closed-trailing-edge thickness coefficient) is
encoded as (a) a short parameter vector of shape and operating-condition
values normalised to their design ranges, (b) a signed distance field sampled
on a coarse Cartesian grid, the input of a convolutional network, (c) an
unordered point cloud sampled uniformly by arc length on the surface, with
outward normals, the input of a PointNet-type network, and (d) a graded
triangle mesh whose nodes and edges form the graph of a graph neural network,
with nodes coloured by boundary type. A second figure averages two airfoils in
three of these representations, and a third gives one airfoil two errors of equal
geometric size and computes the pressure of each with a panel method.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.path import Path as PolygonPath
from scipy.spatial import Delaunay, cKDTree
from skimage.measure import find_contours

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 1
NACA_CODE = "2412"  # 2 % camber at 40 % chord, 12 % thickness
N_SURFACE = 400  # chordwise stations per surface for the exact outline
ALPHA_DEG = 4.0  # angle of attack [deg]
REYNOLDS = 3.0e6  # chord Reynolds number [-]
# design ranges (low, high) used to normalise each parameter to [0, 1]
PARAMETER_RANGES = {
    "camber $m$": (0.0, 0.06),
    "camber position $p$": (0.2, 0.7),
    "thickness $t$": (0.06, 0.20),
    r"$\alpha$ [deg]": (-4.0, 12.0),
    r"$\log_{10} Re$": (6.0, 7.0),
}
GRID_SPACING = 0.025  # SDF grid spacing [chords]
GRID_BOX = (-0.3, 1.3, -0.3, 0.3)  # SDF grid extent [chords]
N_CLOUD = 80  # points in the surface point cloud
H_WALL = 0.012  # mesh spacing on the wall [chords]
SPACING_GROWTH = 0.35  # increase of mesh spacing per chord of wall distance [-]
MESH_DISTANCE = 0.3  # wall distance of the outermost mesh layer [chords]

BLEND_CODES = ("0006", "6406")  # the two thin airfoils that are averaged
ERROR_RMS = 1e-3  # RMS surface displacement of both geometry errors [chords]
RIPPLE_WAVES = 12  # waves along the upper surface
N_PANEL = 241  # chordwise stations per surface in the panel method


def naca4(code=NACA_CODE, n=N_SURFACE):
    """Closed counter-clockwise outline (x, y) of a NACA 4-digit airfoil, unit chord."""
    m, p, t = int(code[0]) / 100, int(code[1]) / 10, int(code[2:]) / 100
    beta = np.linspace(0.0, np.pi, n)
    x = 0.5 * (1.0 - np.cos(beta))  # cosine spacing clusters at both edges
    yt = (t / 0.2) * (
        0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4
    )
    if m > 0:
        yc = np.where(
            x < p,
            m / p**2 * (2 * p * x - x**2),
            m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x - x**2),
        )
        dyc = np.where(x < p, 2 * m / p**2 * (p - x), 2 * m / (1 - p) ** 2 * (p - x))
    else:
        yc, dyc = np.zeros_like(x), np.zeros_like(x)
    theta = np.arctan(dyc)
    upper = np.column_stack([x - yt * np.sin(theta), yc + yt * np.cos(theta)])
    lower = np.column_stack([x + yt * np.sin(theta), yc - yt * np.cos(theta)])
    # trailing edge -> upper surface -> leading edge -> lower surface -> trailing edge
    return np.vstack([upper[::-1], lower[1:]])


def resample(outline, spacing):
    """Points spaced `spacing` apart in arc length along a closed polyline."""
    closed = np.vstack([outline, outline[:1]])
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(closed, axis=0).T))])
    n = max(int(np.ceil(s[-1] / spacing)), 3)
    targets = np.linspace(0.0, s[-1], n, endpoint=False)
    return np.column_stack([np.interp(targets, s, closed[:, k]) for k in range(2)])


def signed_distance(points, outline):
    """Distance to the outline, negative inside the airfoil."""
    dense = resample(outline, 5e-4)
    distance, _ = cKDTree(dense).query(points)
    inside = PolygonPath(outline).contains_points(points)
    return np.where(inside, -distance, distance)


def normalised_parameters(code=NACA_CODE, alpha=ALPHA_DEG, reynolds=REYNOLDS):
    """Raw and [0, 1]-normalised values of the parameter vector."""
    raw = [
        int(code[0]) / 100,
        int(code[1]) / 10,
        int(code[2:]) / 100,
        alpha,
        np.log10(reynolds),
    ]
    ranges = np.array(list(PARAMETER_RANGES.values()))
    return np.array(raw), (np.array(raw) - ranges[:, 0]) / (ranges[:, 1] - ranges[:, 0])


def sdf_grid(outline):
    """Cell-centre coordinates and SDF values on the coarse CNN input grid."""
    x0, x1, y0, y1 = GRID_BOX
    xs = np.arange(x0 + 0.5 * GRID_SPACING, x1, GRID_SPACING)
    ys = np.arange(y0 + 0.5 * GRID_SPACING, y1, GRID_SPACING)
    gx, gy = np.meshgrid(xs, ys)
    phi = signed_distance(np.column_stack([gx.ravel(), gy.ravel()]), outline)
    return xs, ys, phi.reshape(gx.shape)


def point_cloud(outline, n=N_CLOUD, seed=SEED):
    """Random surface points (uniform in arc length) and their outward unit normals."""
    rng = np.random.default_rng(seed)
    closed = np.vstack([outline, outline[:1]])
    seg = np.diff(closed, axis=0)
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*seg.T))])
    targets = rng.uniform(0.0, s[-1], n)
    pts = np.column_stack([np.interp(targets, s, closed[:, k]) for k in range(2)])
    index = np.clip(np.searchsorted(s, targets) - 1, 0, len(seg) - 1)
    tangent = seg[index] / np.hypot(*seg[index].T)[:, None]
    normal = np.column_stack([tangent[:, 1], -tangent[:, 0]])  # outward for CCW outline
    return pts, normal


def mesh_graph(outline):
    """Graded triangle mesh from SDF level sets: nodes, edges and node types.

    Node types: 0 = wall, 1 = fluid, 2 = far-field (outermost layer).
    """
    spacing = lambda d: H_WALL + SPACING_GROWTH * d  # noqa: E731
    wall = resample(outline, H_WALL)
    layers, types = [wall], [np.zeros(len(wall), dtype=int)]

    fine = 0.004
    xs = np.arange(-0.6, 1.6, fine)
    ys = np.arange(-0.6, 0.6, fine)
    gx, gy = np.meshgrid(xs, ys)
    phi = signed_distance(np.column_stack([gx.ravel(), gy.ravel()]), outline)
    phi = phi.reshape(gx.shape)

    d = spacing(0.0)
    while d < MESH_DISTANCE + 1e-9:
        contour = max(find_contours(phi, d), key=len)
        xy = np.column_stack(
            [
                np.interp(contour[:, 1], np.arange(len(xs)), xs),
                np.interp(contour[:, 0], np.arange(len(ys)), ys),
            ]
        )
        layer = resample(xy, spacing(d))
        last = d + spacing(d) > MESH_DISTANCE + 1e-9
        layers.append(layer)
        types.append(np.full(len(layer), 2 if last else 1))
        d += spacing(d)

    nodes = np.vstack(layers)
    node_type = np.concatenate(types)
    triangles = Delaunay(nodes).simplices
    centroids = nodes[triangles].mean(axis=1)
    keep = ~PolygonPath(outline).contains_points(centroids)
    # drop hull triangles that bridge concave parts of the outermost layer
    edge_len = np.max(
        [
            np.hypot(*(nodes[triangles[:, a]] - nodes[triangles[:, b]]).T)
            for a, b in ((0, 1), (1, 2), (2, 0))
        ],
        axis=0,
    )
    keep &= edge_len < 2.0 * spacing(MESH_DISTANCE)
    triangles = triangles[keep]
    pairs = np.vstack(
        [triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]
    )
    edges = np.unique(np.sort(pairs, axis=1), axis=0)
    return nodes, edges, node_type


def panel_pressure(outline, alpha_deg=ALPHA_DEG):
    """Hess-Smith panel method: constant sources on each panel and one vortex strength.

    Takes a closed counter-clockwise outline that starts and ends at the trailing
    edge. Returns panel midpoints, pressure coefficient and lift coefficient.
    """
    a, d = outline[:-1], np.diff(outline, axis=0)
    length = np.hypot(*d.T)
    t = d / length[:, None]  # tangent; the outward normal is (t_y, -t_x)
    n = np.column_stack([t[:, 1], -t[:, 0]])
    mid = a + 0.5 * d
    # Coordinates of every midpoint i in the frame of every panel j.
    r = mid[:, None] - a[None]
    xi = np.einsum("ijk,jk->ij", r, t)
    eta = np.einsum("ijk,jk->ij", r, n)
    np.fill_diagonal(eta, 0.0)
    log = 0.5 * np.log((xi**2 + eta**2) / ((xi - length) ** 2 + eta**2))
    angle = np.arctan2(eta, xi - length) - np.arctan2(eta, xi)
    np.fill_diagonal(angle, np.pi)  # the outer side of the panel
    along, across = log / (2 * np.pi), angle / (2 * np.pi)
    source = along[..., None] * t + across[..., None] * n
    vortex = -across[..., None] * t + along[..., None] * n
    vortex = vortex.sum(axis=1)

    alpha = np.radians(alpha_deg)
    stream = np.array([np.cos(alpha), np.sin(alpha)])
    size = len(mid)
    matrix, rhs = np.zeros((size + 1, size + 1)), np.zeros(size + 1)
    matrix[:size, :size] = np.einsum("ijk,ik->ij", source, n)
    matrix[:size, size] = np.einsum("ik,ik->i", vortex, n)
    rhs[:size] = -n @ stream
    # Kutta condition: equal speeds on the two panels at the trailing edge.
    for i in (0, -1):
        matrix[size, :size] += source[i] @ t[i]
        matrix[size, size] += vortex[i] @ t[i]
        rhs[size] -= stream @ t[i]
    solution = np.linalg.solve(matrix, rhs)
    velocity = stream + np.einsum("ijk,j->ik", source, solution[:-1])
    velocity += solution[-1] * vortex
    cp = 1.0 - np.einsum("ik,ik->i", velocity, t) ** 2
    force = -(cp * length) @ n
    return mid, cp, float(force @ np.array([-np.sin(alpha), np.cos(alpha)]))


def shape_with_error(kind, rms=ERROR_RMS):
    """NACA outline with an error of given RMS normal displacement.

    "bulge" is one broad hump on the upper surface, "ripple" is RIPPLE_WAVES short
    waves. Both vanish at the leading and trailing edges.
    """
    outline = naca4(n=N_PANEL)
    x = outline[:, 0]
    upper = np.arange(len(x)) < N_PANEL
    shape = np.where(upper, np.sin(np.pi * x) ** 2, 0.0)
    if kind == "ripple":
        shape = shape * np.sin(2 * np.pi * RIPPLE_WAVES * x)
    tangent = np.gradient(outline, axis=0)
    tangent /= np.hypot(*tangent.T)[:, None]
    normal = np.column_stack([tangent[:, 1], -tangent[:, 0]])
    ds = np.hypot(*np.gradient(outline, axis=0).T)
    shape *= rms / np.sqrt(np.sum(ds * shape**2) / np.sum(ds))
    return outline + shape[:, None] * normal


def chamfer_rms(first, second):
    """Root of half the Chamfer distance between two outlines, in chords.

    For small displacements this is the RMS distance between the two curves.
    """
    a, b = resample(first, 5e-4), resample(second, 5e-4)
    there, back = cKDTree(b).query(a)[0], cKDTree(a).query(b)[0]
    return float(np.sqrt(0.5 * (np.mean(there**2) + np.mean(back**2))))


def error_study():
    """Distance, pressure error and lift of the two wrong shapes."""
    exact = naca4(n=N_PANEL)
    mid, cp, lift = panel_pressure(exact)
    study = {"exact": {"outline": exact, "x": mid[:, 0], "cp": cp, "lift": lift}}
    for kind in ("bulge", "ripple"):
        outline = shape_with_error(kind)
        mid, cp_wrong, lift = panel_pressure(outline)
        study[kind] = {
            "outline": outline,
            "x": mid[:, 0],
            "cp": cp_wrong,
            "lift": lift,
            "distance": chamfer_rms(exact, outline),
            "cp_rms": float(np.sqrt(np.mean((cp_wrong - cp) ** 2))),
        }
    return study


def blend_study(codes=BLEND_CODES, spacing=0.0025):
    """Average two airfoils by parameters, by coordinates and by distance fields.

    Returns the outlines, the average distance field on a fine grid, and the areas.
    """
    first, second = (naca4(code) for code in codes)
    digits = [[int(c[0]), int(c[1]), int(c[2:])] for c in codes]
    m, thickness = (0.5 * (digits[0][i] + digits[1][i]) for i in (0, 2))
    position = max(digits[0][1], digits[1][1])  # meaningless without camber
    by_parameters = naca4(f"{int(m)}{position}{int(thickness):02d}")
    by_coordinates = 0.5 * (first + second)
    xs = np.arange(-0.1, 1.1, spacing)
    ys = np.arange(-0.1, 0.15, spacing)
    grid = np.stack(np.meshgrid(xs, ys), axis=-1)
    flat = grid.reshape(-1, 2)
    phi = 0.5 * (signed_distance(flat, first) + signed_distance(flat, second))
    phi = phi.reshape(grid.shape[:2])
    return {
        "inputs": (first, second),
        "parameters": by_parameters,
        "coordinates": by_coordinates,
        "field": (xs, ys, phi),
        "areas": {
            "parameters": polygon_area(by_parameters),
            "coordinates": polygon_area(by_coordinates),
            "distance field": float(np.sum(phi < 0) * spacing**2),
        },
    }


def polygon_area(outline):
    """Signed area of a closed outline, positive when counter-clockwise."""
    x, y = outline.T
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def make_figure(outline):
    """Draw the four representations in a 2 x 2 layout."""
    fig, axes = plt.subplots(2, 2, figsize=(13, 6.8), layout="constrained")
    closed = np.vstack([outline, outline[:1]])

    ax = axes[0, 0]
    raw, normed = normalised_parameters()
    colors = [C.blue] * 3 + [C.orange] * 2
    ax.barh(list(PARAMETER_RANGES)[::-1], normed[::-1], color=colors[::-1])
    for i, (width, value) in enumerate(zip(normed[::-1], raw[::-1], strict=True)):
        ax.text(width + 0.02, i, f"{value:.3g}", va="center", fontsize=11)
    ax.set(xlim=(0, 1), xlabel="position within the design range")
    ax.set_title("Parameters: 3 for shape, 2 for flow")
    ax.grid(axis="y", visible=False)

    ax = axes[0, 1]
    xs, ys, phi = sdf_grid(outline)
    lim = np.abs(phi).max()
    half = GRID_SPACING / 2
    image = ax.imshow(
        phi,
        origin="lower",
        extent=(xs[0] - half, xs[-1] + half, ys[0] - half, ys[-1] + half),
        cmap="RdBu_r",
        vmin=-lim,
        vmax=lim,
        interpolation="nearest",
    )
    ax.contour(xs, ys, phi, levels=[0.0], colors=C.orange, linewidths=2)
    ax.plot(*closed.T, "--", color=C.ink, lw=1)
    ax.grid(False)
    fig.colorbar(image, ax=ax, label="signed distance [chords]", shrink=0.75)
    ax.set_title(f"Distance field: {phi.shape[1]} x {phi.shape[0]} values")

    ax = axes[1, 0]
    pts, normal = point_cloud(outline)
    ax.plot(*closed.T, color=C.light, lw=1)
    arrows = {"angles": "xy", "scale_units": "xy", "scale": 15, "width": 0.003}
    ax.quiver(*pts.T, *normal.T, color=C.gray, **arrows)
    ax.plot(*pts.T, "o", color=C.blue, ms=4)
    ax.set(xlim=(-0.15, 1.15), ylim=(-0.25, 0.25))
    ax.set_title(f"Point cloud: {N_CLOUD} points with normals")

    ax = axes[1, 1]
    nodes, edges, node_type = mesh_graph(outline)
    ax.add_collection(LineCollection(nodes[edges], colors="#b5b5b5", linewidths=0.4))
    names = zip(("wall", "fluid", "outer edge"), (C.orange, C.blue, C.violet))
    for kind, (name, color) in enumerate(names):
        ax.plot(*nodes[node_type == kind].T, "o", ms=2.2, color=color, label=name)
    ax.legend(fontsize=10, loc="lower center", ncol=3, markerscale=3)
    ax.set(xlim=(-0.35, 1.35), ylim=(-0.52, 0.36))
    ax.set_title(f"Mesh graph: {len(nodes)} nodes, {len(edges)} edges")

    for ax in (axes[0, 1], axes[1, 0], axes[1, 1]):
        ax.set_aspect("equal")
        ax.set(xlabel="x/c", ylabel="y/c")
    return fig


def plot_blend(study):
    """The mean of two thin airfoils, taken in three representations."""
    fig, axes = plt.subplots(
        3, 1, figsize=(8.4, 6.6), sharex=True, layout="constrained"
    )
    areas = study["areas"]
    for ax in axes:
        for outline in study["inputs"]:
            ax.plot(*outline.T, color="#9a9a9a", lw=1.2)
        ax.set_aspect("equal")
        ax.set(ylabel="y/c", ylim=(-0.05, 0.11), xlim=(-0.03, 1.03))
    for ax, key in zip(axes, ("parameters", "coordinates")):
        ax.fill(*study[key].T, color=C.blue, alpha=0.75, lw=0)
        ax.set_title(f"Mean of the {key}: area {areas[key]:.3f}")
    xs, ys, phi = study["field"]
    axes[2].contourf(xs, ys, phi, levels=[-1, 0], colors=[C.red], alpha=0.75)
    axes[2].set_title(
        f"Mean of the distance fields: area {areas['distance field']:.3f}"
    )
    axes[2].set_xlabel("x/c")
    return fig


def plot_errors(study):
    """Two wrong shapes at the same distance from the truth, and their pressure."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    exact = study["exact"]
    titles = {"bulge": "One broad bulge", "ripple": "Short ripples"}
    for ax, (kind, title) in zip(axes, titles.items()):
        case = study[kind]
        ax.plot(exact["x"], -exact["cp"], color=C.blue, lw=2.5, label="exact shape")
        ax.plot(case["x"], -case["cp"], color=C.red, lw=1.4, label="wrong shape")
        ax.set(xlabel="x/c", ylim=(-1.1, 2.2))
        ax.set_title(f"{title}, distance {1e3 * case['distance']:.2f}/1000 chord")
    axes[0].set_ylabel("suction $-C_p$")
    axes[0].legend(fontsize=11)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    blend = blend_study()
    print("mean of NACA " + " and ".join(BLEND_CODES))
    for name, area in blend["areas"].items():
        print(f"  by {name:15s} area {area:.4f}")
    errors = error_study()
    print(f"exact shape: lift coefficient {errors['exact']['lift']:.4f}")
    for kind in ("bulge", "ripple"):
        case = errors[kind]
        print(
            f"{kind:6s}: distance {case['distance']:.2e}, RMS error of Cp "
            f"{case['cp_rms']:.3f}, lift coefficient {case['lift']:.4f}"
        )

    figures = {
        "surrogate_input_representations.png": make_figure(naca4()),
        "shape_averages.png": plot_blend(blend),
        "shape_error_and_pressure.png": plot_errors(errors),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
