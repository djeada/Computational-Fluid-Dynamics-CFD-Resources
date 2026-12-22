"""Residual history of a Gauss-Seidel solve of the 1D Laplace equation.

Solves u'' = 0 on N points with Dirichlet boundary values, starting from a
random interior guess, and plots the normalised RMS change between successive
iterates on a logarithmic axis until it drops below a convergence criterion.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures, positive_int  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N = 100  # number of grid points
U_LEFT, U_RIGHT = 0.0, 1.0  # Dirichlet boundary values
MAX_ITERATIONS = 50000
CONVERGENCE_CRITERION = 1e-9
SEED = 0


def compute_residual(u, u_old):
    """Normalised RMS change: RMS(u - u_old) / mean(|u_old|)."""
    return np.sqrt(np.mean((u - u_old) ** 2)) / np.mean(np.abs(u_old))


def gauss_seidel_sweep(u):
    """One in-place lexicographic Gauss-Seidel sweep for u[i-1] - 2 u[i] + u[i+1] = 0."""
    for i in range(1, len(u) - 1):
        u[i] = 0.5 * (u[i - 1] + u[i + 1])


def solve(
    n=N,
    max_iterations=MAX_ITERATIONS,
    tol=CONVERGENCE_CRITERION,
    seed=SEED,
):
    """Iterate until the residual is below ``tol`` or ``max_iterations`` is reached.

    Returns the final solution and the list of residuals.
    """
    rng = np.random.default_rng(seed)
    u = rng.random(n)
    u[0], u[-1] = U_LEFT, U_RIGHT

    residuals = []
    for _ in range(max_iterations):
        u_old = u.copy()
        gauss_seidel_sweep(u)
        residual = compute_residual(u, u_old)
        residuals.append(residual)
        if residual < tol:
            break
    return u, residuals


def error_estimate(residuals):
    """Error implied by the last changes, rho / (1 - rho) times the last one.

    rho is the ratio of successive changes, averaged over the last tenth of the run.
    """
    n = max(1, len(residuals) // 10)
    rho = (residuals[-1] / residuals[-1 - n]) ** (1 / n)
    return rho, rho / (1 - rho) * residuals[-1]


def plot_residuals(residuals, tol=CONVERGENCE_CRITERION):
    """The change per sweep on a linear and on a logarithmic iteration axis."""
    iterations = np.arange(1, len(residuals) + 1)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    for ax in (left, right):
        ax.semilogy(iterations, residuals, color=C.blue)
        ax.axhline(tol, color=C.gray, ls="--", lw=1.2)
        ax.set_xlabel("iteration")
    left.text(
        0.03,
        1.6 * tol,
        f"criterion {tol:g}",
        color=C.gray,
        transform=left.get_yaxis_transform(),
    )
    left.set(
        ylabel="normalised change per sweep",
        title="Then a straight line, forever",
        ylim=(tol / 5, 2),
    )
    right.set_xscale("log")
    right.set_title("First a quick drop")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument(
        "--steps",
        type=positive_int,
        default=MAX_ITERATIONS,
        metavar="N",
        help=f"maximum number of iterations (default {MAX_ITERATIONS})",
    )
    args = parser.parse_args(argv)
    use_note_style()

    u, residuals = solve(max_iterations=args.steps)
    exact = np.linspace(U_LEFT, U_RIGHT, N)
    print(
        f"{len(residuals)} iterations, final residual {residuals[-1]:.3e}, "
        f"max error vs exact solution {np.max(np.abs(u - exact)):.3e}"
    )

    if len(residuals) > 1:
        rho, estimate = error_estimate(residuals)
        rms = np.sqrt(np.mean((u - exact) ** 2)) / np.mean(np.abs(u))
        print(f"rate {rho:.6f}: estimated error {estimate:.2e}, true error {rms:.2e}")

    fig = plot_residuals(residuals)

    finish_figures(
        {"variation_of_residual.png": fig}, output=args.output, show=not args.no_show
    )


if __name__ == "__main__":
    main()
