"""Grid convergence of the flow through a square duct, solved on real grids.

Fully developed laminar flow obeys -laplacian(w) = 1 in units of G a^2 / mu, with
w = 0 on the walls. The five-point scheme is solved on N x N intervals and
compared with the exact series solution: once with the algebraic system solved
exactly, and once with an iteration that is stopped too early.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.sparse import diags, identity, kron
from scipy.sparse.linalg import spsolve

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

N_VALUES = (4, 8, 16)  # intervals per side in the profile panel
N_FIELDS = (4, 16, 64)  # intervals per side in the field panels
N_STUDY = (2, 4, 8, 16, 32, 64, 128)  # refinement study
N_LOOSE = (4, 8, 16, 32, 64, 128)  # study with an iterative solver
TOLERANCES = (1e-3, 1e-4, 1e-5)  # stop when the largest change is below tol * max(w)
SERIES_TERMS = 200  # odd terms kept in the exact series

# Everything is scaled: lengths with the side a, velocity with G a^2 / mu, where G is
# the pressure drop per length, and flow rate with G a^4 / mu.


def exact_velocity(x, y):
    """Exact velocity: the plane-channel parabola minus the effect of the side walls."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    w = 0.5 * y * (1 - y)
    for n in range(1, 2 * SERIES_TERMS, 2):
        k = n * np.pi
        # cosh(k (x - 1/2)) / cosh(k / 2), written so that it cannot overflow.
        side = (np.exp(-k * x) + np.exp(-k * (1 - x))) / (1 + np.exp(-k))
        w = w - 4 / k**3 * side * np.sin(k * y)
    return w


def exact_flow_rate():
    """Integral of the exact velocity over the duct."""
    k = np.pi * np.arange(1, 2 * SERIES_TERMS, 2)
    return 1 / 12 - np.sum(16 * np.tanh(k / 2) / k**5)


def solve_duct(n):
    """Solve the five-point equations on n x n intervals; returns nodal values."""
    m = n - 1
    t = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(m, m))
    a = kron(t, identity(m)) + kron(identity(m), t)
    w = np.zeros((n + 1, n + 1))
    w[1:-1, 1:-1] = np.reshape(spsolve(a.tocsc(), np.full(m * m, 1 / n**2)), (m, m))
    return w


def solve_duct_iteratively(n, tolerance, max_sweeps=200_000):
    """Red-black Gauss-Seidel from w = 0, stopped when the change per sweep is small.

    Returns the last iterate and the number of sweeps. A small change does not
    mean a small error, which is the point of the comparison.
    """
    w = np.zeros((n + 1, n + 1))
    i, j = np.indices((n - 1, n - 1))
    red = (i + j) % 2 == 0
    for sweep in range(1, max_sweeps + 1):
        change = 0.0
        for color in (red, ~red):
            neighbours = w[:-2, 1:-1] + w[2:, 1:-1] + w[1:-1, :-2] + w[1:-1, 2:]
            new = np.where(color, 0.25 * (neighbours + 1 / n**2), w[1:-1, 1:-1])
            change = max(change, np.max(np.abs(new - w[1:-1, 1:-1])))
            w[1:-1, 1:-1] = new
        if change < tolerance * np.max(w):
            return w, sweep
    raise RuntimeError("the iteration did not reach the tolerance")


def flow_rate(w):
    """Trapezoidal rule over the duct; the wall values are zero."""
    return np.sum(w) / (w.shape[0] - 1) ** 2


def refinement_study(n_values=N_STUDY):
    """Relative errors of the centre velocity and the flow rate on every grid."""
    centre, rate = exact_velocity(0.5, 0.5), exact_flow_rate()
    fields = [solve_duct(n) for n in n_values]
    centre_error = [w[n // 2, n // 2] / centre - 1 for n, w in zip(n_values, fields)]
    return np.array(centre_error), np.array([flow_rate(w) / rate - 1 for w in fields])


def loose_study(n_values=N_LOOSE, tolerances=TOLERANCES):
    """Relative flow-rate error for each stopping tolerance (rows) and grid."""
    rate = exact_flow_rate()
    return np.array(
        [
            [flow_rate(solve_duct_iteratively(n, tol)[0]) / rate - 1 for n in n_values]
            for tol in tolerances
        ]
    )


def plot_fields():
    """The same flow stored in a few, many and very many numbers."""
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), layout="constrained")
    top = exact_velocity(0.5, 0.5)
    for ax, n in zip(axes, N_FIELDS):
        x = np.linspace(0, 1, n + 1)
        image = ax.pcolormesh(
            x, x, solve_duct(n).T, cmap=BLUES, vmin=0, vmax=top, shading="nearest"
        )
        ax.add_patch(plt.Rectangle((0, 0), 1, 1, fill=False, ec=C.gray, lw=1.2))
        unknowns = (n - 1) ** 2
        ax.set(title=f"{unknowns:,} unknowns", xlabel="x / a", aspect="equal")
        ax.set(xlim=(0, 1), ylim=(0, 1))
        ax.set(xticks=(0, 0.5, 1), yticks=(0, 0.5, 1))
        ax.grid(False)
    axes[0].set_ylabel("y / a")
    fig.colorbar(image, ax=axes, label=r"velocity $w$ [$G a^2/\mu$]")
    return fig


def plot_convergence():
    """Profiles on three grids, and the error against the spacing."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    fine = np.linspace(0, 1, 301)
    left.plot(fine, exact_velocity(fine, 0.5), color=C.blue, label="exact")
    styles = zip(N_VALUES, (C.red, C.orange, C.aqua), ("o", "s", "^"))
    for n, color, marker in styles:
        w = solve_duct(n)[:, n // 2]
        x = np.linspace(0, 1, n + 1)
        left.plot(x, w, marker + ":", color=color, lw=1.2, label=f"N = {n}")
    left.set(
        xlabel="x / a, through the centre",
        ylabel=r"velocity $w$ [$G a^2/\mu$]",
        title="Every grid gives a smooth answer",
        ylim=(0, 0.08),
    )
    left.legend(loc="lower center")
    h = 1 / np.array(N_STUDY)
    centre, rate = refinement_study()
    right.loglog(h, 100 * np.abs(rate), "o-", color=C.orange, label="flow rate")
    right.loglog(h, 100 * np.abs(centre), "s-", color=C.violet, label="centre velocity")
    right.loglog(h, 400 * h**2, ":", color=C.gray, lw=1.5, label="slope 2")
    right.set(
        xlabel="grid spacing h / a",
        ylabel="error [%]",
        title="Half the spacing, a quarter of the error",
    )
    right.xaxis.set_minor_formatter(NullFormatter())
    right.legend()
    fig.tight_layout()
    return fig


def plot_loose_tolerance(errors):
    """Refining the grid makes the answer worse if the iteration stops too early."""
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    colors = (C.red, C.orange, C.violet)
    for tolerance, color, error in zip(TOLERANCES, colors, errors):
        exponent = int(round(np.log10(tolerance)))
        label = f"stopped at change $10^{{{exponent}}}$"
        ax.semilogx(N_LOOSE, 100 * error, "o-", color=color, label=label)
    _, converged = refinement_study(N_LOOSE)
    ax.semilogx(N_LOOSE, 100 * converged, "s-", color=C.blue, label="fully converged")
    ax.axhline(0, color=C.gray, lw=1)
    ax.set_xticks(N_LOOSE, [str(n) for n in N_LOOSE])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set(
        xlabel="intervals per side N",
        ylabel="error of the flow rate [%]",
        title="A finer grid, a worse answer: the iteration stopped too early",
    )
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(f"exact: centre {exact_velocity(0.5, 0.5):.7f}, flow {exact_flow_rate():.7f}")
    centre, rate = refinement_study()
    previous = None
    for n, e_centre, e_rate in zip(N_STUDY, centre, rate):
        order = "" if previous is None else f", order {np.log2(previous / e_rate):.2f}"
        print(f"N = {n:3d}: centre {e_centre:+.3%}, flow rate {e_rate:+.3%}{order}")
        previous = e_rate
    errors = loose_study()
    for tolerance, row in zip(TOLERANCES, errors):
        print(f"stopped at {tolerance:g}: " + " ".join(f"{e:+.2%}" for e in row))
    figures = {
        "duct_flow_grids.png": plot_fields(),
        "comparing_grid_convergence.png": plot_convergence(),
        "loose_tolerance.png": plot_loose_tolerance(errors),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
