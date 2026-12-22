"""Learning a mesh-size field for a 1D convection-diffusion boundary layer.

Solves -eps u'' + u' = 0 on [0, 1] with u(0) = 0, u(1) = 1, whose solution
has an outflow boundary layer of width eps = 1/Pe. For training Peclet numbers
the optimal mesh density for the piecewise-linear L2 error is computed from the
exact second derivative, and a ridge regression on two features (log10 Pe and
the wall distance in layer units) learns the log density. For unseen Peclet
numbers the predicted density is turned into a mesh by equidistribution, the
linear finite-element problem is solved, and the L2 error is compared with
uniform meshes and with meshes built from the exact second derivative. The
learned mesh is also compared with the classical loop of solving, estimating
the curvature and remeshing.
"""

import sys
from itertools import combinations_with_replacement
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

TRAIN_PECLET = [10, 20, 50, 100, 200, 500, 1000]  # Pe = U L / D of training cases
TEST_PECLET = [30, 300, 3000]  # unseen cases (3000 lies outside the training range)
POLY_DEGREE = 4  # total degree of the polynomial features
RIDGE = 1e-8  # ridge penalty on the polynomial coefficients
DENSITY_EXPONENT = 0.4  # rho ~ |u''|^(2/5) minimises the L2 interpolation error
NODE_COUNTS = np.array([10, 14, 20, 28, 40, 57, 80, 113, 160, 226, 320])
N_SHOW = 20  # number of elements in the solution panel
N_FINE_UNIFORM = 4001  # uniform part of the fine reference grid
N_FINE_LAYER = 3000  # extra points clustered geometrically in the layer
LOOP_PECLET = (300, 3000)  # cases of the comparison with the classical loop
N_LOOP = 40  # elements in that comparison
N_SOLVES = 9  # flow solutions in that comparison
ADAPTED = "adapted (exact $u''$)"
LEARNED = "ML-predicted size field"


def exact_solution(x, pe):
    """u(x) = (exp(Pe (x - 1)) - exp(-Pe)) / (1 - exp(-Pe)), overflow-free."""
    return (np.exp(pe * (x - 1.0)) - np.exp(-pe)) / (1.0 - np.exp(-pe))


def exact_second_derivative(x, pe):
    return pe**2 * np.exp(pe * (x - 1.0)) / (1.0 - np.exp(-pe))


def reference_grid(pe):
    """Fine grid on [0, 1] that resolves the layer of width 1/Pe."""
    layer = 1.0 - np.logspace(-5, 1.5, N_FINE_LAYER) / pe
    grid = np.concatenate([np.linspace(0.0, 1.0, N_FINE_UNIFORM), layer])
    return np.unique(np.clip(grid, 0.0, 1.0))


def normalised(x, rho):
    """Scale a density so that its integral over [0, 1] is one."""
    return rho / np.trapezoid(rho, x)


def optimal_density(x, pe):
    """Regularised equidistribution density (1 + |u''|/alpha)^(2/5).

    alpha = (int |u''|^(2/5) dx)^(5/2) is the integral choice: it puts a
    Pe-independent share (about half) of the nodes inside the layer.
    """
    curvature = np.abs(exact_second_derivative(x, pe))
    alpha = np.trapezoid(curvature**DENSITY_EXPONENT, x) ** (1.0 / DENSITY_EXPONENT)
    return normalised(x, (1.0 + curvature / alpha) ** DENSITY_EXPONENT)


def equidistribute(x, rho, n_elements):
    """Nodes x_j with equal density mass int rho dx between neighbours."""
    mass = np.concatenate([[0.0], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * np.diff(x))])
    nodes = np.interp(np.linspace(0.0, mass[-1], n_elements + 1), mass, x)
    nodes[0], nodes[-1] = 0.0, 1.0
    return nodes


def solve_fem(nodes, pe, upwind=False):
    """Linear Galerkin FE for -eps u'' + u' = 0 with Dirichlet ends.

    upwind=True adds the diffusivity h/2 in each element, which turns the scheme into
    first-order upwinding and removes the oscillations of coarse meshes.
    """
    h = np.diff(nodes)
    eps = 1.0 / pe + (0.5 * h if upwind else 0.0)
    n = nodes.size
    lower = np.zeros(n)  # A[i, i-1]
    diag = np.zeros(n)
    upper = np.zeros(n)  # A[i, i+1]
    # Element matrix: eps/h [[1, -1], [-1, 1]] + 1/2 [[-1, 1], [-1, 1]].
    diag[:-1] += eps / h - 0.5
    diag[1:] += eps / h + 0.5
    upper[:-1] += -eps / h + 0.5
    lower[1:] += -eps / h - 0.5
    rhs = np.zeros(n)
    diag[[0, -1]] = 1.0
    upper[0] = lower[-1] = 0.0
    rhs[-1] = 1.0
    banded = np.zeros((3, n))
    banded[0, 1:] = upper[:-1]
    banded[1] = diag
    banded[2, :-1] = lower[1:]
    return solve_banded((1, 1), banded, rhs)


def l2_error(nodes, u_h, pe):
    x = np.unique(np.concatenate([reference_grid(pe), nodes]))
    diff = np.interp(x, nodes, u_h) - exact_solution(x, pe)
    return np.sqrt(np.trapezoid(diff**2, x))


def features(x, pe, scaled=True):
    """Polynomial features of (log10 Pe, log10(1 + (1 - x) Pe)).

    scaled=False replaces the second input, the wall distance in units of the layer
    thickness, by the plain position x.
    """
    s = np.full_like(x, np.log10(pe))
    xi = np.log10(1.0 + (1.0 - x) * pe) / 3.0 if scaled else x
    base = [s / 3.0, xi]  # roughly O(1) inputs
    columns = [np.ones_like(x)]
    for degree in range(1, POLY_DEGREE + 1):
        for combo in combinations_with_replacement(range(2), degree):
            columns.append(np.prod([base[i] for i in combo], axis=0))
    return np.column_stack(columns)


def training_set(peclets, n_points=300, scaled=True):
    """Feature rows and log10 density targets sampled on each training case."""
    rows, targets = [], []
    for pe in peclets:
        x = reference_grid(pe)
        rho = optimal_density(x, pe)
        pick = np.linspace(0, x.size - 1, n_points).astype(int)
        rows.append(features(x[pick], pe, scaled))
        targets.append(np.log10(rho[pick]))
    return np.vstack(rows), np.concatenate(targets)


def fit_ridge(phi, y, ridge=RIDGE):
    """Ridge regression coefficients (Phi^T Phi + lambda I)^-1 Phi^T y."""
    gram = phi.T @ phi + ridge * np.eye(phi.shape[1])
    return np.linalg.solve(gram, phi.T @ y)


def predicted_density(x, pe, coef, scaled=True):
    return normalised(x, 10.0 ** (features(x, pe, scaled) @ coef))


def input_study(n_elements=N_LOOP):
    """Training RMSE and L2 errors with the scaled and with the plain wall distance."""
    study = {}
    for name, scaled in (("distance / layer", True), ("plain position", False)):
        phi, y = training_set(TRAIN_PECLET, scaled=scaled)
        coef = fit_ridge(phi, y)
        errors = []
        for pe in TEST_PECLET:
            x = reference_grid(pe)
            rho = predicted_density(x, pe, coef, scaled)
            nodes = equidistribute(x, rho, n_elements)
            errors.append(l2_error(nodes, solve_fem(nodes, pe), pe))
        study[name] = (float(np.sqrt(np.mean((phi @ coef - y) ** 2))), errors)
    return study


def error_curves(pe, coef, node_counts=NODE_COUNTS):
    """L2 error of uniform, optimally adapted and ML-predicted meshes."""
    x = reference_grid(pe)
    densities = {
        ADAPTED: optimal_density(x, pe),
        LEARNED: predicted_density(x, pe, coef),
    }
    curves = {"uniform": []}
    curves.update({name: [] for name in densities})
    for n in node_counts:
        nodes = np.linspace(0.0, 1.0, n + 1)
        curves["uniform"].append(l2_error(nodes, solve_fem(nodes, pe), pe))
        for name, rho in densities.items():
            nodes = equidistribute(x, rho, n)
            curves[name].append(l2_error(nodes, solve_fem(nodes, pe), pe))
    return {name: np.array(values) for name, values in curves.items()}


def remesh(nodes, u, pe):
    """One cycle of classical adaptation: estimate |u''|, build a density, new nodes.

    The second derivative comes from differences of the element slopes, and the
    density has the same regularised form as in `optimal_density`.
    """
    slopes = np.diff(u) / np.diff(nodes)
    centres = 0.5 * (nodes[1:] + nodes[:-1])
    curvature = np.abs(np.diff(slopes) / np.diff(centres))
    x = np.union1d(reference_grid(pe), nodes)
    curvature = np.interp(x, nodes[1:-1], curvature)
    alpha = np.trapezoid(curvature**DENSITY_EXPONENT, x) ** (1.0 / DENSITY_EXPONENT)
    rho = normalised(x, (1.0 + curvature / alpha) ** DENSITY_EXPONENT)
    return equidistribute(x, rho, nodes.size - 1)


def adaptation_history(nodes, pe, solves, upwind=False):
    """L2 error of the Galerkin solution after each cycle of `remesh`.

    With upwind=True the curvature is taken from an upwind solution, which is
    inaccurate but free of oscillations. The reported error is still Galerkin's.
    """
    errors = []
    for _ in range(solves):
        u = solve_fem(nodes, pe)
        errors.append(l2_error(nodes, u, pe))
        nodes = remesh(nodes, solve_fem(nodes, pe, upwind) if upwind else u, pe)
    return np.array(errors)


def loop_study(coef, n_elements=N_LOOP, solves=N_SOLVES):
    """Adaptation from a uniform and from a learned mesh at two Peclet numbers."""
    study = {}
    for pe in LOOP_PECLET:
        x = reference_grid(pe)
        uniform = np.linspace(0.0, 1.0, n_elements + 1)
        learned = equidistribute(x, predicted_density(x, pe, coef), n_elements)
        best = equidistribute(x, optimal_density(x, pe), n_elements)
        study[pe] = {
            "from a uniform mesh": adaptation_history(uniform, pe, solves),
            "uniform, upwind estimate": adaptation_history(uniform, pe, solves, True),
            "from the learned mesh": adaptation_history(learned, pe, solves),
            "exact curvature": l2_error(best, solve_fem(best, pe), pe),
        }
    return study


STYLES = {
    "uniform": {"color": C.gray, "marker": "s", "ls": "-"},
    ADAPTED: {"color": C.blue, "marker": "o", "ls": "-"},
    LEARNED: {"color": C.orange, "marker": "^", "ls": "--"},
}


def plot_solutions(pe=TEST_PECLET[1], n=N_SHOW):
    """The same number of elements, spread evenly and by the density."""
    x = reference_grid(pe)
    fine = np.linspace(0.8, 1.0, 1500)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    meshes = {
        f"{n} equal elements": (np.linspace(0, 1, n + 1), C.red),
        f"{n} elements by curvature": (
            equidistribute(x, optimal_density(x, pe), n),
            C.orange,
        ),
    }
    for ax, (title, (nodes, color)) in zip(axes, meshes.items()):
        ax.plot(fine, exact_solution(fine, pe), color=C.blue, lw=3, label="exact")
        ax.plot(nodes, solve_fem(nodes, pe), "o-", color=color, lw=1.5, ms=5)
        ax.lines[-1].set_label("finite elements")
        ax.set(xlim=(0.8, 1.005), ylim=(-1.0, 1.15), xlabel="x", title=title)
        ax.legend(fontsize=10, loc="upper left")
    axes[0].set_ylabel("u")
    fig.tight_layout()
    return fig


def make_figure(coef, curves_by_pe):
    """Predicted size fields, and errors inside and outside the training range."""
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.6))
    ax = axs[0]
    for pe, color in zip(TEST_PECLET, (C.aqua, C.violet, C.red)):
        x = reference_grid(pe)
        x = x[x < 1.0]
        h_opt = 1.0 / (N_SHOW * optimal_density(x, pe))
        h_ml = 1.0 / (N_SHOW * predicted_density(x, pe, coef))
        ax.loglog(1.0 - x, h_opt, color=color, label=f"Pe = {pe}")
        ax.loglog(1.0 - x, h_ml, color=C.ink, lw=1.2, ls="--")
    ax.plot([], [], "--", color=C.ink, lw=1.2, label="learned")
    ax.set(xlim=(1e-5, 1.0), xlabel="distance from the wall", ylabel="element size")
    ax.set_title(f"Size fields for {N_SHOW} elements")
    ax.legend(fontsize=10, loc="lower right")
    titles = ("Pe = 300: inside the training range", "Pe = 3000: outside")
    for ax, title, curves in zip(axs[1:], titles, curves_by_pe.values()):
        for name, err in curves.items():
            ax.loglog(NODE_COUNTS, err, **STYLES[name], label=name)
        ax.set(xlabel="number of elements", ylabel="$L^2$ error", title=title)
        ax.set_ylim(2e-7, 40)
        ticks = (10, 20, 40, 80, 160, 320)
        ax.set_xticks(ticks, [str(t) for t in ticks])
        ax.minorticks_off()
    axs[1].legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def plot_loop(study):
    """Error after each solve of the classical loop, for two Peclet numbers."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    styles = {
        "from a uniform mesh": (C.red, "s"),
        "uniform, upwind estimate": (C.violet, "D"),
        "from the learned mesh": (C.orange, "^"),
    }
    for ax, (pe, curves) in zip(axes, study.items()):
        for name, (color, marker) in styles.items():
            solves = np.arange(1, curves[name].size + 1)
            ax.semilogy(solves, curves[name], marker=marker, color=color, label=name)
        ax.axhline(curves["exact curvature"], color=C.blue, ls="--", lw=1.3)
        ax.lines[-1].set_label("mesh from the exact curvature")
        ax.set(xlabel="number of flow solutions", title=f"Pe = {pe}", ylim=(2e-5, 6))
    axes[0].set_ylabel(f"$L^2$ error with {N_LOOP} elements")
    axes[0].legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    phi, y = training_set(TRAIN_PECLET)
    coef = fit_ridge(phi, y)
    rmse = np.sqrt(np.mean((phi @ coef - y) ** 2))
    print(f"training RMSE of log10 density: {rmse:.3e} ({y.size} samples)")

    curves_by_pe = {}
    for pe in TEST_PECLET:
        curves = error_curves(pe, coef)
        for name, err in curves.items():
            print(
                f"Pe = {pe:5d}  {name:26s} L2 error N=20: {err[2]:.2e}, "
                f"N=80: {err[6]:.2e}, N=320: {err[-1]:.2e}"
            )
        if pe != TEST_PECLET[0]:
            curves_by_pe[pe] = curves

    study = loop_study(coef)
    for pe, curves in study.items():
        print(f"\nPe = {pe}, {N_LOOP} elements, error after each solution")
        for name, err in curves.items():
            print(f"{name:26s}" + " ".join(f"{e:.1e}" for e in np.atleast_1d(err)))

    print(f"\ninput of the regression: RMSE, L2 error with {N_LOOP} elements")
    for name, (rmse, errors) in input_study().items():
        listed = ", ".join(f"Pe {p}: {e:.1e}" for p, e in zip(TEST_PECLET, errors))
        print(f"{name:18s} {rmse:.3f}  {listed}")

    figures = {
        "mesh_uniform_and_adapted.png": plot_solutions(),
        "adaptive_mesh_sizing.png": make_figure(coef, curves_by_pe),
        "mesh_adaptation_loop.png": plot_loop(study),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
