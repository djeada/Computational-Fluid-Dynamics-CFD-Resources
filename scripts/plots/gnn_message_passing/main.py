"""Show how far information travels through message passing on a CFD mesh graph.

A graded unstructured triangle mesh is built around a circular cylinder by
placing nodes on concentric rings whose spacing grows away from the wall,
filling the rest of the box with a jittered grid, and triangulating with
scipy's Delaunay routine. The mesh edges form the graph of a graph neural
network. The first figure colours the nodes by hop distance from one wake
node and shows the receptive field after 1, 2, 4 and 8 message-passing steps.
The second figure runs a linear message-passing update whose messages are
cotangent-weighted differences between neighbours. That update is the
vertex-centred finite-volume discretisation of the diffusion equation, so a
Gaussian blob spreads at the analytical rate while the integral of the field
is conserved to round-off. Two more figures show what goes wrong: small random
errors in the messages create or destroy the transported quantity unless both
ends of an edge use the same message, and a pressure field, which depends on the
whole domain, cannot be computed with a few layers.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import Delaunay

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

SEED = 3
RADIUS = 0.5  # cylinder radius [m]
BOX = (-2.5, 6.0, -2.5, 2.5)  # x_min, x_max, y_min, y_max [m]
H_WALL = 0.04  # node spacing on the cylinder wall [m]
SPACING_GROWTH = 0.15  # increase of spacing per metre of wall distance [-]
H_FAR = 0.25  # node spacing far from the cylinder [m]
JITTER = 0.25  # random shift of far-field nodes, as a fraction of H_FAR
SOURCE_POINT = (0.62, 0.0)  # node whose receptive field is shown [m]
HOP_STEPS = (1, 2, 4, 8)  # message-passing steps shown in the first figure
ZOOM = (-1.2, 2.2, -1.25, 1.25)  # view window for the receptive-field panels [m]

KAPPA = 1.0  # diffusivity [m^2/s]
BLOB_CENTRE = (1.0, 0.45)  # centre of the initial Gaussian [m]
BLOB_SIGMA = 0.1  # standard deviation of the initial Gaussian [m]
SNAPSHOT_TIMES = (0.0, 0.02, 0.1)  # times of the field panels [s]
WEIGHT_FLOOR = 1e-12  # cotangent weights below this are treated as zero [-]
DT_SAFETY = 0.9  # fraction of the positivity-preserving explicit time step

MESSAGE_ERROR = 0.05  # relative standard deviation of the errors put on the messages
POISSON_LAYERS = 60  # largest number of layers in the pressure experiment


def spacing(wall_distance):
    """Target node spacing as a function of distance from the cylinder wall."""
    return np.minimum(H_WALL + SPACING_GROWTH * wall_distance, H_FAR)


def cylinder_mesh(seed=SEED):
    """Return node coordinates and triangles of a graded mesh around the cylinder."""
    rng = np.random.default_rng(seed)
    points = []
    radius, ring = RADIUS, 0
    while spacing(radius - RADIUS) < H_FAR:
        h = spacing(radius - RADIUS)
        n_theta = int(np.ceil(2.0 * np.pi * radius / h))
        theta = 2.0 * np.pi * (np.arange(n_theta) + 0.5 * (ring % 2)) / n_theta
        points.append(np.column_stack([radius * np.cos(theta), radius * np.sin(theta)]))
        radius += h
        ring += 1
    ring_edge = radius

    x_min, x_max, y_min, y_max = BOX
    xs = np.linspace(x_min, x_max, int(round((x_max - x_min) / H_FAR)) + 1)
    ys = np.linspace(y_min, y_max, int(round((y_max - y_min) / H_FAR)) + 1)
    gx, gy = np.meshgrid(xs, ys)
    grid = np.column_stack([gx.ravel(), gy.ravel()])
    on_box = (
        np.isclose(grid[:, 0], x_min)
        | np.isclose(grid[:, 0], x_max)
        | np.isclose(grid[:, 1], y_min)
        | np.isclose(grid[:, 1], y_max)
    )
    shift = JITTER * H_FAR * rng.uniform(-1.0, 1.0, size=grid.shape)
    grid = grid + np.where(on_box[:, None], 0.0, shift)
    keep = np.hypot(grid[:, 0], grid[:, 1]) > ring_edge + 0.3 * H_FAR
    points.append(grid[keep])

    points = np.vstack(points)
    triangles = Delaunay(points).simplices
    centroids = points[triangles].mean(axis=1)
    triangles = triangles[np.hypot(centroids[:, 0], centroids[:, 1]) > RADIUS]
    return points, triangles


def unique_edges(triangles):
    """Return the undirected edges of a triangulation as sorted index pairs."""
    pairs = np.vstack(
        [triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]
    )
    return np.unique(np.sort(pairs, axis=1), axis=0)


def adjacency(n_nodes, edges):
    """Symmetric CSR adjacency matrix of an undirected edge list."""
    data = np.ones(2 * len(edges))
    rows = np.concatenate([edges[:, 0], edges[:, 1]])
    cols = np.concatenate([edges[:, 1], edges[:, 0]])
    return sparse.csr_matrix((data, (rows, cols)), shape=(n_nodes, n_nodes))


def hop_distances(n_nodes, edges, source):
    """Breadth-first search: number of edges from `source` to each node (-1 if unreachable)."""
    graph = adjacency(n_nodes, edges)
    hops = np.full(n_nodes, -1, dtype=int)
    hops[source] = 0
    frontier = np.array([source])
    level = 0
    while frontier.size:
        level += 1
        neighbours = np.unique(graph[frontier].indices)
        frontier = neighbours[hops[neighbours] < 0]
        hops[frontier] = level
    return hops


def cotangent_weights(points, triangles):
    """Edge list and cotangent weights w_uv = (cot a + cot b) / 2 of the P1 Laplacian.

    For a piecewise-linear field, w_uv * (h_u - h_v) is the diffusive flux
    from u to v through the median-dual face that crosses the edge, so the
    weights define a vertex-centred finite-volume scheme. Weights below
    WEIGHT_FLOOR (round-off around zero where four nodes are cocircular, or
    negative for obtuse boundary angles) are set to zero.
    """
    pairs, weights = [], []
    for k in range(3):
        i, j, o = triangles[:, k], triangles[:, (k + 1) % 3], triangles[:, (k + 2) % 3]
        a = points[i] - points[o]
        b = points[j] - points[o]
        cross = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        cot = np.einsum("ij,ij->i", a, b) / cross
        pairs.append(np.sort(np.column_stack([i, j]), axis=1))
        weights.append(0.5 * cot)
    pairs = np.vstack(pairs)
    weights = np.concatenate(weights)
    edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
    summed = np.bincount(inverse.ravel(), weights=weights, minlength=len(edges))
    return edges, np.where(summed > WEIGHT_FLOOR, summed, 0.0)


def lumped_areas(points, triangles):
    """Control-volume area of each node: one third of the adjacent triangle areas."""
    p0, p1, p2 = (points[triangles[:, k]] for k in range(3))
    area = 0.5 * np.abs(
        (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1])
        - (p1[:, 1] - p0[:, 1]) * (p2[:, 0] - p0[:, 0])
    )
    nodal = np.zeros(len(points))
    for k in range(3):
        np.add.at(nodal, triangles[:, k], area / 3.0)
    return nodal


def stable_time_step(edges, weights, areas, kappa=KAPPA):
    """Largest explicit step that keeps every update a convex combination."""
    degree = np.bincount(
        edges.ravel(), weights=np.repeat(weights, 2), minlength=len(areas)
    )
    return float(np.min(areas / (kappa * np.maximum(degree, 1e-300))))


def message_passing_step(h, edges, weights, areas, dt, kappa=KAPPA):
    """One linear message-passing update that discretises dh/dt = kappa * laplacian(h).

    Each directed edge u -> v carries the message w_uv (h_u - h_v), messages
    are summed at the receiving node, and the node update adds
    dt * kappa / A_v times the aggregate to h_v.
    """
    u, v = edges[:, 0], edges[:, 1]
    flux = weights * (h[u] - h[v])  # message from u to v; v -> u carries -flux
    aggregate = np.bincount(v, weights=flux, minlength=len(h))
    aggregate -= np.bincount(u, weights=flux, minlength=len(h))
    return h + dt * kappa * aggregate / areas


def gaussian(points, centre, sigma):
    """Normalised 2D Gaussian with standard deviation `sigma` at each point."""
    r2 = (points[:, 0] - centre[0]) ** 2 + (points[:, 1] - centre[1]) ** 2
    return np.exp(-0.5 * r2 / sigma**2) / (2.0 * np.pi * sigma**2)


def spread_variance(points, h, areas):
    """Per-direction variance of the field about its centroid, sigma^2."""
    mass = np.sum(areas * h)
    centre = (areas * h) @ points / mass
    r2 = np.sum((points - centre) ** 2, axis=1)
    return 0.5 * np.sum(areas * h * r2) / mass


def run_diffusion(points, triangles, times=SNAPSHOT_TIMES):
    """March the message-passing diffusion and record snapshots and diagnostics."""
    edges, weights = cotangent_weights(points, triangles)
    areas = lumped_areas(points, triangles)
    dt = DT_SAFETY * stable_time_step(edges, weights, areas)
    h = gaussian(points, BLOB_CENTRE, BLOB_SIGMA)
    t, snapshots = 0.0, {}
    history = {"t": [0.0], "variance": [spread_variance(points, h, areas)]}
    mass0 = np.sum(areas * h)
    for target in times:
        while t < target - 1e-12:
            step = min(dt, target - t)
            h = message_passing_step(h, edges, weights, areas, step)
            t += step
            history["t"].append(t)
            history["variance"].append(spread_variance(points, h, areas))
        snapshots[target] = h.copy()
    drift = abs(np.sum(areas * h) - mass0) / mass0
    return snapshots, history, dt, drift


def rollout_with_errors(points, triangles, conservative, seed=SEED):
    """Diffusion with a fixed random error on every message, as after training.

    With conservative=False the two directions of an edge get different errors, as in
    an ordinary graph network. With True they share one message with opposite signs.
    Returns times, the integral relative to its start, and the relative L2 error.
    """
    rng = np.random.default_rng(seed)
    edges, weights = cotangent_weights(points, triangles)
    areas = lumped_areas(points, triangles)
    dt = DT_SAFETY * stable_time_step(edges, weights, areas)
    u, v = edges.T
    to_v = weights * (1.0 + MESSAGE_ERROR * rng.standard_normal(len(edges)))
    if conservative:
        to_u = to_v
    else:
        to_u = weights * (1.0 + MESSAGE_ERROR * rng.standard_normal(len(edges)))
    h = exact = gaussian(points, BLOB_CENTRE, BLOB_SIGMA)
    start = np.sum(areas * h)
    times, total, error = [0.0], [1.0], [0.0]
    for step in range(1, int(SNAPSHOT_TIMES[-1] / dt) + 1):
        gain = np.bincount(v, to_v * (h[u] - h[v]), len(h))
        gain += np.bincount(u, to_u * (h[v] - h[u]), len(h))
        h = h + dt * KAPPA * gain / areas
        exact = message_passing_step(exact, edges, weights, areas, dt)
        times.append(step * dt)
        total.append(np.sum(areas * h) / start)
        difference = np.sum(areas * (h - exact) ** 2) / np.sum(areas * exact**2)
        error.append(np.sqrt(difference))
    return np.array(times), np.array(total), np.array(error)


def pressure_experiment(points, triangles, source, layers=POISSON_LAYERS):
    """How well k layers can solve -laplacian(p) = point source, p = 0 on the box.

    Returns the exact discrete p, the hop distances, the smallest possible error for
    any network that knows only k hops, and the errors of k Jacobi and k
    conjugate-gradient iterations, all as relative L2 norms for k = 0..layers.
    """
    edges, weights = cotangent_weights(points, triangles)
    n = len(points)
    rows, cols = np.concatenate([edges, edges[:, ::-1]]).T
    off = sparse.csr_matrix((np.tile(weights, 2), (rows, cols)), shape=(n, n))
    x_min, x_max, y_min, y_max = BOX
    on_box = np.isclose(points[:, 0], x_min) | np.isclose(points[:, 0], x_max)
    on_box |= np.isclose(points[:, 1], y_min) | np.isclose(points[:, 1], y_max)
    free = np.flatnonzero(~on_box)
    diagonal = np.asarray(off.sum(axis=1)).ravel()
    matrix = (sparse.diags(diagonal) - off).tocsr()[free][:, free]
    rhs = (free == source).astype(float)
    p = spsolve(matrix.tocsc(), rhs)
    hops = hop_distances(n, edges, source)
    norm = np.linalg.norm(p)

    ks = np.arange(layers + 1)
    bound = np.array([np.linalg.norm(p[hops[free] > k]) for k in ks]) / norm
    jacobi, q = [1.0], np.zeros(free.size)
    for _ in range(layers):
        q = q + (rhs - matrix @ q) / diagonal[free]
        jacobi.append(np.linalg.norm(q - p) / norm)
    gradient, q = [1.0], np.zeros(free.size)
    r = d = rhs
    for _ in range(layers):
        a = matrix @ d
        step = (r @ r) / (d @ a)
        q, new = q + step * d, r - step * a
        d = new + (new @ new) / (r @ r) * d
        r = new
        gradient.append(np.linalg.norm(q - p) / norm)
    full = np.zeros(n)
    full[free] = p
    return full, hops, bound, np.array(jacobi), np.array(gradient)


def draw_edges(ax, points, edges, color="#d5d5d5", width=0.4):
    """Draw every mesh edge as a thin line."""
    ax.add_collection(LineCollection(points[edges], colors=color, linewidths=width))


def style_axes(ax, window):
    """Equal-aspect axes limited to `window` with the cylinder drawn in grey."""
    ax.add_patch(plt.Circle((0.0, 0.0), RADIUS, color=C.gray, zorder=3))
    ax.set(xlim=window[:2], ylim=window[2:], xlabel="x [m]", ylabel="y [m]")
    ax.set_aspect("equal")
    ax.grid(False)


def receptive_field_figure(points, edges, hops, source):
    """The nodes one wake node hears after 2 and 8 layers, and the share reached."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), layout="constrained")
    for ax, k in zip(axes, (2, 8)):
        draw_edges(ax, points, edges)
        reached = hops <= k
        ax.plot(*points[reached].T, "o", color=C.blue, ms=4)
        ax.plot(*points[source], "*", color=C.orange, ms=15)
        style_axes(ax, ZOOM)
        ax.set_title(f"{k} layers: {reached.sum()} of {len(points)} nodes")
    ax = axes[2]
    ks = np.arange(hops.max() + 1)
    fraction = 100 * np.array([np.mean(hops <= k) for k in ks])
    ax.plot(ks, fraction, color=C.blue)
    ax.plot((2, 8), fraction[[2, 8]], "o", color=C.orange, ms=8)
    ax.set(xlabel="number of layers", ylabel="nodes reached [%]", ylim=(0, 102))
    ax.set_title("The whole mesh takes 35 layers")
    return fig


def diffusion_figure(points, triangles, snapshots, history):
    """Field snapshots of the message-passing diffusion and the variance growth."""
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.9), layout="constrained")
    for ax, t in zip(axes[:3], SNAPSHOT_TIMES, strict=True):
        h = snapshots[t]
        filled = ax.tripcolor(
            *points.T, triangles, h / h.max(), cmap=BLUES, shading="gouraud", vmin=0.0
        )
        style_axes(ax, (-1.0, 2.2, -1.2, 1.7))
        ax.set_title(f"t = {t:g} s, peak {h.max():.1f}")
    fig.colorbar(filled, ax=axes[2], label="relative to the peak", shrink=0.85)
    ax = axes[3]
    t = np.asarray(history["t"])
    ax.plot(t, BLOB_SIGMA**2 + 2.0 * KAPPA * t, color=C.blue, label="exact, no body")
    ax.plot(t, history["variance"], "--", color=C.orange, label="message passing")
    ax.set(xlabel="time [s]", ylabel=r"variance of the blob [m$^2$]")
    ax.set_title("Spreading at the right rate")
    ax.legend(fontsize=10, loc="upper left")
    return fig


def conservation_figure(points, triangles):
    """Integral and error of rollouts whose messages are slightly wrong."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    for conservative, color, label in (
        (False, C.red, "separate message in each direction"),
        (True, C.blue, "one message, opposite signs"),
    ):
        t, total, error = rollout_with_errors(points, triangles, conservative)
        left.plot(t, total, color=color, label=label)
        right.plot(t, 100 * error, color=color, label=label)
    left.set(xlabel="time [s]", ylabel="total amount, relative to the start")
    left.set_title("What leaves must arrive")
    left.legend(fontsize=10, loc="best")
    right.set(xlabel="time [s]", ylabel="error of the field [%]", ylim=(0, None))
    right.set_title("The same size of message error")
    fig.tight_layout()
    return fig


def pressure_figure(points, triangles, source, result):
    """A pressure field that fills the domain, and what k layers can know of it."""
    p, _, bound, jacobi, gradient = result
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.5), layout="constrained")
    filled = left.tricontourf(*points.T, triangles, p, levels=12, cmap=BLUES)
    left.plot(*points[source], "*", color=C.orange, ms=14, zorder=4)
    style_axes(left, BOX)
    left.set_title("Pressure of one source")
    fig.colorbar(filled, ax=left, label="p", shrink=0.8)
    ks = np.arange(bound.size)
    right.semilogy(ks, jacobi, color=C.violet, label="Jacobi iteration")
    right.semilogy(ks, gradient, color=C.blue, label="conjugate gradients")
    right.semilogy(ks, np.maximum(bound, 1e-9), color=C.red, label="cannot be beaten")
    right.set(xlabel="number of layers or iterations", ylabel="relative error")
    right.set_ylim(1e-3, 2)
    right.set_title("Few layers cannot know the pressure")
    right.legend(fontsize=10, loc="lower left")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    points, triangles = cylinder_mesh()
    edges = unique_edges(triangles)
    source = int(np.argmin(np.hypot(*(points - np.array(SOURCE_POINT)).T)))
    hops = hop_distances(len(points), edges, source)
    for k in HOP_STEPS:
        print(f"k = {k}: {np.sum((hops >= 0) & (hops <= k))} nodes reached")
    print(f"nodes {len(points)}, edges {len(edges)}, max hops {hops.max()}")

    snapshots, history, dt, drift = run_diffusion(points, triangles)
    print(
        f"dt = {dt:.2e} s, steps = {len(history['t']) - 1}, "
        f"sigma^2 = {history['variance'][-1]:.4f} "
        f"(free space {BLOB_SIGMA**2 + 2 * KAPPA * SNAPSHOT_TIMES[-1]:.4f}), "
        f"mass drift = {drift:.1e}"
    )
    for conservative in (False, True):
        _, total, error = rollout_with_errors(points, triangles, conservative)
        name = "shared message" if conservative else "separate messages"
        print(f"{name}: final total {total[-1]:.4f}, field error {error[-1]:.4f}")
    result = pressure_experiment(points, triangles, source)
    print("layers  bound    Jacobi   CG      (relative error of the pressure)")
    for k in (4, 8, 15, 30, 60):
        print(f"{k:4d}  " + "  ".join(f"{curve[k]:7.4f}" for curve in result[2:]))

    figures = {
        "gnn_message_passing.png": receptive_field_figure(points, edges, hops, source),
        "gnn_message_passing_diffusion.png": diffusion_figure(
            points, triangles, snapshots, history
        ),
        "gnn_conservation.png": conservation_figure(points, triangles),
        "gnn_pressure_reach.png": pressure_figure(points, triangles, source, result),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
