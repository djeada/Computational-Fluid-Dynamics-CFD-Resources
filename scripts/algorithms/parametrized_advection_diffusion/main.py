"""Finite elements and a reduced basis for 1D advection-diffusion with a parameter.

Solves -mu u'' + u' = 1 on (0, 1) with u = 0 at both ends for diffusivities mu
between 0.01 and 1 with piecewise-linear finite elements. The exact solution is
known, so every constant and error bound of the theory can be checked: the
coercivity and continuity constants, the stability bound, the error of a mesh
that does not resolve the boundary layer (with and without SUPG stabilization)
and the point at which a reduced basis becomes more accurate than its own mesh.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

MU_MIN, MU_MAX = 0.01, 1.0  # diffusivity range (length 1, speed 1) [-]
MU_SHOWN = (1.0, 0.1, 0.01)
COARSE_CELLS = 10  # mesh of the oscillation example
CELL_COUNTS = (5, 10, 20, 40, 80, 160, 320, 640)
TRUTH_CELLS = (100, 800)  # meshes of the reduced-basis comparison
MU_REDUCED_MIN = 0.02  # smallest diffusivity of the reduced-basis study
N_REDUCED = 10  # largest reduced basis
N_TEST = 40  # test parameters of the reduced-basis study
GAUSS_POINTS = 12  # quadrature points per cell for the error norms


def exact(x, mu):
    """u = x - (exp((x - 1) / mu) - exp(-1 / mu)) / (1 - exp(-1 / mu))."""
    low = np.exp(-1.0 / mu)
    return x - (np.exp((x - 1.0) / mu) - low) / (1.0 - low)


def exact_slope(x, mu):
    return 1.0 - np.exp((x - 1.0) / mu) / (mu * (1.0 - np.exp(-1.0 / mu)))


def operators(n_cells):
    """Interior-node matrices: X_ij = (phi_j', phi_i'), C_ij = (phi_j', phi_i), f."""
    h, n = 1.0 / n_cells, n_cells - 1
    up, down = np.eye(n, k=1), np.eye(n, k=-1)
    diffusion = (2.0 * np.eye(n) - up - down) / h
    convection = 0.5 * (up - down)
    return diffusion, convection, np.full(n, h)


def solve(n_cells, mu, supg=False):
    """Nodal values of the P1 solution, including both boundary zeros.

    SUPG adds tau (u', v') to the form, with the tau that makes the nodal
    values exact for this problem: tau = h/2 (coth P - 1/P), P = h / (2 mu).
    The load is constant, so its SUPG term tau (1, v') vanishes.
    """
    diffusion, convection, load = operators(n_cells)
    added = 0.0
    if supg:
        peclet = 0.5 / (n_cells * mu)
        added = 0.5 / n_cells * (1.0 / np.tanh(peclet) - 1.0 / peclet)
    u = np.linalg.solve((mu + added) * diffusion + convection, load)
    return np.concatenate([[0.0], u, [0.0]])


def constants(n_cells, mu):
    """Discrete coercivity and continuity constants in the norm ||v'||.

    With X = L L^T the form becomes the matrix L^-1 A L^-T. Its symmetric part
    gives alpha, its largest singular value gamma.
    """
    diffusion, convection, _ = operators(n_cells)
    inverse = np.linalg.inv(np.linalg.cholesky(diffusion))
    scaled = inverse @ (mu * diffusion + convection) @ inverse.T
    alpha = np.linalg.eigvalsh(0.5 * (scaled + scaled.T))[0]
    return alpha, np.linalg.svd(scaled, compute_uv=False)[0]


def errors(nodal, mu):
    """Errors ||u' - u_h'|| and ||u - u_h|| by Gauss quadrature in every cell."""
    n_cells = nodal.size - 1
    h = 1.0 / n_cells
    points, weights = np.polynomial.legendre.leggauss(GAUSS_POINTS)
    s = 0.5 * (points + 1.0)
    x = (np.arange(n_cells)[:, None] + s) * h
    slope = np.diff(nodal)[:, None] / h
    value = nodal[:-1, None] + slope * s * h
    w = 0.5 * h * weights
    h1 = np.sqrt(np.sum(w * (exact_slope(x, mu) - slope) ** 2))
    l2 = np.sqrt(np.sum(w * (exact(x, mu) - value) ** 2))
    return h1, l2


def exact_norm(mu):
    """||u'|| of the exact solution, from integrating u'^2 by hand."""
    low = np.exp(-1.0 / mu)
    return np.sqrt((1.0 + low) / (2.0 * mu * (1.0 - low)) - 1.0)


def reduced_basis_study(n_cells, n_max=N_REDUCED):
    """Largest relative error against the truth and against the exact solution."""
    diffusion, convection, load = operators(n_cells)
    snapshots_mu = np.geomspace(MU_REDUCED_MIN, MU_MAX, n_max)
    # Endpoints first, then the points in between, to spread small bases.
    order = np.argsort([(k * 0.618) % 1 for k in range(n_max)])
    test = np.geomspace(MU_REDUCED_MIN, MU_MAX, N_TEST)
    truth = np.array([solve(n_cells, mu)[1:-1] for mu in test])
    basis = np.zeros((n_cells - 1, 0))
    to_truth, to_exact = [], []
    for mu in snapshots_mu[order]:
        z = solve(n_cells, mu)[1:-1]
        for _ in range(2):  # Gram-Schmidt in the X inner product, twice
            z = z - basis @ (basis.T @ (diffusion @ z))
        basis = np.column_stack([basis, z / np.sqrt(z @ diffusion @ z)])
        reduced_x = basis.T @ diffusion @ basis
        reduced_c = basis.T @ convection @ basis
        reduced_f = basis.T @ load
        worst_truth = worst_exact = 0.0
        for mu_test, u_h in zip(test, truth, strict=True):
            a = np.linalg.solve(mu_test * reduced_x + reduced_c, reduced_f)
            u_n = basis @ a
            e = u_h - u_n
            norm = exact_norm(mu_test)
            worst_truth = max(worst_truth, np.sqrt(e @ diffusion @ e) / norm)
            nodal = np.concatenate([[0.0], u_n, [0.0]])
            worst_exact = max(worst_exact, errors(nodal, mu_test)[0] / norm)
        to_truth.append(worst_truth)
        to_exact.append(worst_exact)
    return np.array(to_truth), np.array(to_exact)


def plot_solutions():
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    x = np.concatenate([np.linspace(0, 0.9, 200), np.linspace(0.9, 1, 400)])
    for mu, color in zip(MU_SHOWN, (C.aqua, C.orange, C.blue)):
        left.plot(x, exact(x, mu), color=color, label=rf"$\mu = {mu:g}$")
    left.set(
        xlabel="$x$",
        ylabel=r"$u(x;\mu)$",
        title="Less diffusion, a thinner layer",
    )
    left.legend(loc="upper left")

    mus = np.geomspace(MU_MIN, MU_MAX, 60)
    ratio = [np.divide(*constants(100, mu)[::-1]) for mu in mus[::6]]
    right.loglog(mus, 1 + 1 / (np.pi * mus), "--", color=C.gray, label="simple bound")
    right.loglog(
        mus, np.sqrt(1 + 1 / (2 * np.pi * mus) ** 2), color=C.blue, label="exact"
    )
    right.loglog(mus[::6], ratio, "o", color=C.blue, label="computed, 100 cells")
    right.set(
        xlabel=r"diffusivity $\mu$",
        ylabel=r"$\gamma/\alpha$",
        title="The guarantee weakens as diffusion fades",
    )
    right.legend(loc="upper right")
    return fig


def plot_galerkin(mu=MU_MIN):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    fine = np.concatenate([np.linspace(0, 0.9, 100), np.linspace(0.9, 1, 300)])
    nodes = np.linspace(0, 1, COARSE_CELLS + 1)
    left.plot(fine, exact(fine, mu), color=C.blue, label="exact")
    left.plot(nodes, solve(COARSE_CELLS, mu), "o-", color=C.red, label="Galerkin")
    left.plot(
        nodes, solve(COARSE_CELLS, mu, supg=True), "s--", color=C.orange, label="SUPG"
    )
    left.set(
        xlabel="$x$",
        ylabel="$u$",
        title=rf"Ten cells, $\mu = {mu:g}$: the layer is missed",
    )
    left.legend(loc="upper left")
    h = 1.0 / np.array(CELL_COUNTS)
    for value, color in ((0.1, C.orange), (0.01, C.blue)):
        relative = [errors(solve(n, value), value)[0] for n in CELL_COUNTS]
        relative = np.array(relative) / exact_norm(value)
        right.loglog(h, relative, "o-", color=color, label=rf"$\mu = {value:g}$")
        right.axvline(2 * value, color=color, ls=":", lw=1.2)
    right.loglog(h, 2.4 * h, "--", color=C.gray, label="slope 1")
    right.set(
        xlabel="cell size $h$",
        ylabel=r"$\|u' - u_h'\| \, / \, \|u'\|$",
        title=r"Convergence starts at $h \approx 2\mu$ (dotted)",
    )
    right.legend(loc="lower right")
    return fig


def plot_floor():
    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    n = np.arange(1, N_REDUCED + 1)
    for cells, color in zip(TRUTH_CELLS, (C.orange, C.blue), strict=True):
        to_truth, to_exact = reduced_basis_study(cells)
        ax.semilogy(n, to_exact, "o-", color=color, label=f"{cells} cells: to exact")
        ax.semilogy(n, to_truth, "--", color=color, label=f"{cells} cells: to truth")
    ax.set(
        xticks=n,
        ylim=(5e-6, 3),
        xlabel="reduced basis size $N$",
        ylabel=r"largest relative error in $\|u'\|$",
        title="A reduced basis cannot beat its own mesh",
    )
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print("   mu    alpha    gamma   gamma/alpha   ||u'||   bound ||f||/alpha")
    for mu in MU_SHOWN:
        alpha, gamma = constants(100, mu)
        bound = 1.0 / (np.sqrt(12.0) * mu)
        print(
            f"{mu:5.2f}  {alpha:7.4f}  {gamma:7.4f}  {gamma / alpha:9.3f}"
            f"  {exact_norm(mu):9.4f}  {bound:9.4f}"
        )
    h1, l2 = errors(solve(COARSE_CELLS, MU_MIN), MU_MIN)
    best, _ = errors(exact(np.linspace(0, 1, COARSE_CELLS + 1), MU_MIN), MU_MIN)
    print(
        f"{COARSE_CELLS} cells, mu = {MU_MIN}: Galerkin error {h1:.3f} (slope),"
        f" {l2:.3f} (value); interpolant {best:.3f}; ratio {h1 / best:.3f}"
    )
    for cells in TRUTH_CELLS:
        to_truth, to_exact = reduced_basis_study(cells)
        print(
            f"{cells} cells, error to truth: {np.array2string(to_truth, precision=2)}"
        )
        print(
            f"{cells} cells, error to exact: {np.array2string(to_exact, precision=2)}"
        )
    finish_figures(
        {
            "advection_diffusion_family.png": plot_solutions(),
            "galerkin_oscillations.png": plot_galerkin(),
            "truth_error_floor.png": plot_floor(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
