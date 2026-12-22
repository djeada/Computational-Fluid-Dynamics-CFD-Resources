"""Code verification of a 2D Poisson solver with the method of manufactured solutions.

A second-order five-point finite-difference solver for -lap(phi) = f on the
unit square, with Dirichlet conditions on three sides and a Neumann condition
on x = 1, is verified against a chosen smooth solution phi_m. The source term
and boundary data are derived from phi_m analytically, the discrete error is
measured on a sequence of grids, and the observed order of accuracy is
compared with the formal order 2. A second solver, identical except that the
Neumann boundary uses a first-order one-sided difference, shows how the test
exposes a boundary-treatment bug: its observed order drops to 1.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from matplotlib.ticker import NullFormatter
from scipy.sparse.linalg import spsolve

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, use_note_style  # noqa: E402
from _plotting import C as COLOR

# Manufactured solution phi_m = exp(A x) sin(pi y + B) + C cos(K pi x)
# (dimensionless; the unit square has side length 1).
A = 0.5  # growth rate of the exponential part in x
B = 0.4  # phase shift in y, so phi_m is non-zero on y = 0 and y = 1
C = 0.25  # amplitude of the cosine part
K = 1.25  # wavenumber factor of the cosine part

N_SEQUENCE = (8, 16, 32, 64, 128, 256)  # intervals per side, refinement ratio 2
N_FIELD = 32  # grid used for the error-field panels


def manufactured(x, y):
    """Manufactured solution phi_m(x, y)."""
    return np.exp(A * x) * np.sin(np.pi * y + B) + C * np.cos(K * np.pi * x)


def manufactured_dx(x, y):
    """Derivative d(phi_m)/dx, the Neumann data on x = 1."""
    return A * np.exp(A * x) * np.sin(np.pi * y + B) - C * K * np.pi * np.sin(
        K * np.pi * x
    )


def manufactured_source(x, y):
    """Source term f = -lap(phi_m), derived by hand from phi_m."""
    return -(A**2 - np.pi**2) * np.exp(A * x) * np.sin(np.pi * y + B) + C * (
        K * np.pi
    ) ** 2 * np.cos(K * np.pi * x)


def solve_poisson(n, neumann_order=2):
    """Solve -lap(phi) = f on n x n intervals with the manufactured data.

    Dirichlet values phi_m are imposed on x = 0, y = 0 and y = 1. On x = 1 the
    Neumann condition d(phi)/dx = g is imposed either with a ghost node and the
    five-point equation at the boundary node (``neumann_order=2``) or with the
    one-sided difference (phi_N - phi_{N-1}) / h = g (``neumann_order=1``, the
    deliberate bug). Returns the node coordinates and the full nodal solution
    with shape (n + 1, n + 1) indexed [i, j] for (x_i, y_j).
    """
    if neumann_order not in (1, 2):
        raise ValueError("neumann_order must be 1 or 2")
    h = 1.0 / n
    x = np.linspace(0.0, 1.0, n + 1)
    y = np.linspace(0.0, 1.0, n + 1)
    phi = np.zeros((n + 1, n + 1))
    phi[0, :] = manufactured(0.0, y)
    phi[:, 0] = manufactured(x, 0.0)
    phi[:, -1] = manufactured(x, 1.0)

    # Unknowns: i = 1..n (x = 1 included), j = 1..n-1.
    ni, nj = n, n - 1

    def index(i, j):
        return (i - 1) * nj + (j - 1)

    rows, cols, vals = [], [], []
    rhs = np.zeros(ni * nj)

    def add(row, i, j, coef):
        """Add coef * phi_{i,j}: unknowns go to the matrix, known values to rhs."""
        if 1 <= i <= n and 1 <= j <= n - 1:
            rows.append(row)
            cols.append(index(i, j))
            vals.append(coef)
        else:
            rhs[row] -= coef * phi[i, j]

    for i in range(1, n + 1):
        for j in range(1, n):
            row = index(i, j)
            if i < n:
                # Interior five-point equation, multiplied by h^2.
                add(row, i, j, 4.0)
                for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                    add(row, i + di, j + dj, -1.0)
                rhs[row] += h**2 * manufactured_source(x[i], y[j])
            elif neumann_order == 2:
                # Ghost node phi_{n+1,j} = phi_{n-1,j} + 2 h g_j substituted
                # into the five-point equation at the boundary node.
                add(row, i, j, 4.0)
                add(row, i - 1, j, -2.0)
                add(row, i, j - 1, -1.0)
                add(row, i, j + 1, -1.0)
                rhs[row] += h**2 * manufactured_source(x[i], y[j])
                rhs[row] += 2.0 * h * manufactured_dx(x[i], y[j])
            else:
                # First-order one-sided difference, multiplied by h.
                add(row, i, j, 1.0)
                add(row, i - 1, j, -1.0)
                rhs[row] += h * manufactured_dx(x[i], y[j])

    matrix = sp.csr_matrix((vals, (rows, cols)), shape=(ni * nj, ni * nj))
    phi[1:, 1:-1] = spsolve(matrix, rhs).reshape(ni, nj)
    return x, y, phi


def error_norms(n, neumann_order=2):
    """Discrete L2 (root-mean-square over all nodes) and max-norm errors."""
    x, y, phi = solve_poisson(n, neumann_order)
    xx, yy = np.meshgrid(x, y, indexing="ij")
    err = phi - manufactured(xx, yy)
    return np.sqrt(np.mean(err**2)), np.max(np.abs(err))


def observed_orders(errors, ratio=2.0):
    """Observed order log(e_k / e_{k+1}) / log(r) between consecutive grids."""
    errors = np.asarray(errors)
    return np.log(errors[:-1] / errors[1:]) / np.log(ratio)


def convergence_study(n_sequence=N_SEQUENCE):
    """Error norms of both solvers on every grid of the sequence."""
    n = np.array(n_sequence)
    results = {}
    for order in (2, 1):
        norms = np.array([error_norms(k, order) for k in n])
        results[order] = {"l2": norms[:, 0], "linf": norms[:, 1]}
    return n, results


def plot_error_maps(n=N_FIELD):
    """The chosen solution and where each solver departs from it."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), sharey=True)
    fine = np.linspace(0.0, 1.0, 201)
    xx, yy = np.meshgrid(fine, fine, indexing="ij")
    mesh = axes[0].pcolormesh(xx, yy, manufactured(xx, yy), cmap=BLUES)
    fig.colorbar(mesh, ax=axes[0], label=r"$\varphi_m$")
    axes[0].set(title="The chosen solution", ylabel="y")
    for ax, order, title in (
        (axes[1], 2, "Error, ghost node"),
        (axes[2], 1, "Error, one-sided difference"),
    ):
        x, y, phi = solve_poisson(n, order)
        gx, gy = np.meshgrid(x, y, indexing="ij")
        err = 1000 * (phi - manufactured(gx, gy))
        size = np.max(np.abs(err))
        mesh = ax.pcolormesh(
            gx, gy, err, cmap="RdBu_r", vmin=-size, vmax=size, shading="gouraud"
        )
        fig.colorbar(mesh, ax=ax, label=r"error $\times\,10^3$")
        ax.set(title=title)
    for ax in axes:
        ax.set(xlabel="x", aspect="equal")
        ax.grid(False)
    fig.tight_layout()
    return fig


def plot_orders(n_seq, results):
    """The slope is the verdict: 2 for the correct code, 1 for the bug."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    h = 1.0 / n_seq
    cases = ((1, COLOR.red, "one-sided difference"), (2, COLOR.blue, "ghost node"))
    for order, color, label in cases:
        for norm, line, name in (("linf", "o-", "largest"), ("l2", "s--", "mean")):
            e = results[order][norm]
            left.loglog(h, e, line, color=color, ms=5, lw=1.6, label=f"{label}, {name}")
        p = observed_orders(results[order]["l2"])
        right.semilogx(n_seq[1:], p, "o-", color=color, label=label)
        right.axhline(order, color=COLOR.gray, lw=1)
    left.set(
        xlabel="grid spacing h",
        ylabel="error",
        title="Both errors fall, only one falls fast enough",
        ylim=(1e-7, 1),
    )
    left.legend(fontsize=10, loc="lower right")
    right.set_xticks(n_seq[1:], [str(n) for n in n_seq[1:]])
    right.xaxis.set_minor_formatter(NullFormatter())
    right.set(
        xlabel="intervals per side N of the finer grid",
        ylabel="observed order (mean error)",
        title="The slope is the verdict",
        ylim=(0.6, 2.4),
    )
    right.legend(fontsize=10, loc="center right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    n_seq, results = convergence_study()
    for order, name in ((2, "ghost-node Neumann"), (1, "one-sided Neumann (bug)")):
        print(f"{name}:")
        p_l2 = observed_orders(results[order]["l2"])
        p_linf = observed_orders(results[order]["linf"])
        for k, n in enumerate(n_seq):
            line = (
                f"  N = {n:4d}: L2 = {results[order]['l2'][k]:.3e}, "
                f"Linf = {results[order]['linf'][k]:.3e}"
            )
            if k > 0:
                line += f", p(L2) = {p_l2[k - 1]:.3f}, p(Linf) = {p_linf[k - 1]:.3f}"
            print(line)

    figures = {
        "method_of_manufactured_solutions.png": plot_orders(n_seq, results),
        "mms_error_maps.png": plot_error_maps(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
