"""Optimize the gap of a slider bearing with an adjoint gradient.

The lubrication pressure under a flat pad depends on the gap in each of 100
cells. One extra linear solve gives the derivative of the load with respect to
all 100 gaps. The script compares that gradient with finite differences, follows
a gradient optimization from the best straight taper to the stepped pad found by
Rayleigh, and runs the optimized pad at gaps it was not designed for.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solveh_banded
from scipy.optimize import minimize, minimize_scalar

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_CELLS = 100  # cells along the pad, each with its own gap
MAX_GAP = 4.0  # upper bound on the gap [minimum gaps]
STEPS = np.logspace(-14, 0, 57)  # finite-difference steps [minimum gaps]
SOLVER_NOISE = 1e-6  # relative scatter of a load from an unconverged solver
SEED = 1
RAYLEIGH_RATIO = 1 + np.sqrt(3) / 2  # gap before the step / gap behind it
RAYLEIGH_POSITION = RAYLEIGH_RATIO**1.5 / (1 + RAYLEIGH_RATIO**1.5)  # of L


def pressure_matrix(gap):
    """Tridiagonal matrix (diagonal, off-diagonal) of the pressure equation."""
    k = gap**3 * gap.size
    return k[:-1] + k[1:], -k[1:-1]


def solve(gap, rhs):
    diagonal, off = pressure_matrix(gap)
    banded = np.vstack([np.append(0.0, off), diagonal])
    return np.concatenate([[0.0], solveh_banded(banded, rhs), [0.0]])


def pressure(gap):
    """Pressure at the cell edges from (H^3 P')' = H', P = 0 at both ends.

    x is divided by the pad length L, H by the minimum gap h0 and P by
    6 mu U L / h0^2. The pad is fixed and the wall below it moves towards +x.
    """
    return solve(gap, gap[:-1] - gap[1:])


def load(gap):
    """Load per unit width, divided by 6 mu U L^2 / h0^2 (trapezoidal rule)."""
    return pressure(gap)[1:-1].sum() / gap.size


def load_and_gradient(gap):
    """Load and its derivative with respect to every gap: two linear solves."""
    n = gap.size
    p = pressure(gap)
    adjoint = solve(gap, np.full(n - 1, 1.0 / n))
    slope_p, slope_a = np.diff(p) * n, np.diff(adjoint)
    return p[1:-1].sum() / n, slope_a * (1 - 3 * gap**2 * slope_p)


def taper(ratio, n=N_CELLS):
    """Straight gap from ratio at the entry to 1 at the exit, at cell centres."""
    x = (np.arange(n) + 0.5) / n
    return ratio + (1 - ratio) * x


def best_taper():
    """Entry gap and load of the best straight taper."""
    result = minimize_scalar(
        lambda r: -load(taper(r)), bounds=(1.1, 4), method="bounded"
    )
    return result.x, -result.fun


def rayleigh_load():
    """Exact load of the step pad with the best step."""
    ratio, position = RAYLEIGH_RATIO, RAYLEIGH_POSITION
    peak = (ratio - 1) / (ratio**3 / position + 1 / (1 - position))
    return 0.5 * peak


def optimize(start):
    """L-BFGS-B with the adjoint gradient; returns the gaps and all iterates."""
    iterates = [start.copy()]

    def objective(gap):
        value, gradient = load_and_gradient(gap)
        return -100 * value, -100 * gradient  # scaled so the default tolerances fit

    result = minimize(
        objective,
        start,
        jac=True,
        method="L-BFGS-B",
        bounds=[(1.0, MAX_GAP)] * start.size,
        callback=lambda gap: iterates.append(gap.copy()),
        options={"maxiter": 500, "ftol": 1e-13, "gtol": 1e-9},
    )
    return result.x, iterates, result.nfev


def difference_errors(gap, cell, steps=STEPS, noise=0.0, seed=SEED):
    """Relative error of one-sided differences for the gap in one cell."""
    rng = np.random.default_rng(seed)
    exact = load_and_gradient(gap)[1][cell]
    base = load(gap) * (1 + noise * rng.standard_normal())
    errors = []
    for step in steps:
        moved = gap.copy()
        moved[cell] += step
        value = load(moved) * (1 + noise * rng.standard_normal())
        errors.append(abs((value - base) / step - exact) / abs(exact))
    return np.array(errors)


def off_design(shape, gaps):
    """Load at each minimum gap, relative to the best load at that same gap.

    ``shape`` is the profile minus one, in units of the design gap. The pad is
    rigid, so the profile is gap + shape.
    """
    return np.array([load(g + shape) * g**2 for g in gaps]) / rayleigh_load()


def plot_gradient(gap):
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), layout="constrained")
    x = (np.arange(gap.size) + 0.5) / gap.size
    _, gradient = load_and_gradient(gap)
    axs[0].plot(x, 1e3 * gradient, color=C.blue, label="adjoint, 2 solves")
    differences = []
    for cell in range(0, gap.size, 6):
        up, down = gap.copy(), gap.copy()
        up[cell] += 1e-4
        down[cell] -= 1e-4
        differences.append(1e3 * (load(up) - load(down)) / 2e-4)
    axs[0].plot(
        x[::6],
        differences,
        "o",
        color=C.orange,
        label="central differences, 2 solves per point",
    )
    axs[0].axhline(0, color=C.gray, lw=1)
    axs[0].set(
        xlabel="position $x/L$",
        ylabel=r"$\partial W/\partial H_i$ [$10^{-3}$]",
        title="Open the gap in front, close it behind",
    )
    axs[0].legend(loc="lower left")
    cell = gap.size // 4
    axs[1].loglog(
        STEPS,
        difference_errors(gap, cell, noise=SOLVER_NOISE),
        color=C.red,
        label=r"solver converged to $10^{-6}$",
    )
    axs[1].loglog(
        STEPS,
        difference_errors(gap, cell),
        color=C.blue,
        label="solver converged to round-off",
    )
    axs[1].set(
        xlabel="difference step [minimum gaps]",
        ylabel="relative error of the derivative",
        title="Differences need the right step",
        ylim=(1e-9, 1e9),
    )
    axs[1].legend(loc="upper right")
    return fig


def plot_optimization(start, final, iterates):
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.6), layout="constrained")
    x = np.linspace(0, 1, start.size + 1)
    chosen = [
        (start, C.orange, "best taper"),
        (iterates[5], C.gray, "after 5 iterations"),
        (final, C.blue, "optimum"),
    ]
    for gap, colour, name in chosen:
        axs[0].stairs(gap, x, color=colour, label=name, lw=2, baseline=None)
        axs[1].plot(x, pressure(gap), color=colour, label=name)
    axs[0].set(
        xlabel="position $x/L$",
        ylabel="gap $H = h/h_0$",
        title="The gap becomes a step",
        ylim=(0, 2.9),
    )
    axs[0].legend(loc="lower left")
    axs[1].set(
        xlabel="position $x/L$",
        ylabel=r"pressure $p\,h_0^2/(6\mu U L)$",
        title="More area under the pressure",
        ylim=(0, 0.085),
    )
    loads = [load(gap) for gap in iterates]
    axs[2].plot(range(len(loads)), loads, "o-", ms=4, color=C.blue)
    axs[2].axhline(rayleigh_load(), color=C.gray, ls=":")
    axs[2].text(
        len(loads) - 1,
        rayleigh_load() + 0.0002,
        "Rayleigh's step (1918)",
        color=C.gray,
        ha="right",
        va="bottom",
    )
    axs[2].set(
        xlabel="iteration",
        ylabel=r"load $W h_0^2/(6\mu U L^2)$",
        title="The load reaches Rayleigh's value",
        ylim=(0.026, 0.036),
    )
    return fig


def plot_off_design(start, final):
    gaps = np.linspace(0.25, 3.0, 111)
    fig, ax = plt.subplots(figsize=(8.5, 4.8), layout="constrained")
    ax.plot(gaps, off_design(final - 1, gaps), color=C.blue, label="optimized step")
    ax.plot(gaps, off_design(start - 1, gaps), color=C.orange, label="best taper")
    ax.axvline(1, color=C.gray, ls=":")
    ax.text(1.03, 0.06, "design point", color=C.gray)
    ax.set(
        xlabel="minimum gap in use / design gap",
        ylabel="load / best load at that gap",
        title="Each pad is best at the gap it was drawn for",
        ylim=(0, 1.05),
    )
    ax.legend(loc="lower right")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    ratio, taper_load = best_taper()
    start = taper(ratio)
    final, iterates, evaluations = optimize(start)
    print(f"best taper: entry gap {ratio:.3f}, load {taper_load:.5f}")
    print(f"Rayleigh step: gap {RAYLEIGH_RATIO:.3f} up to x = {RAYLEIGH_POSITION:.3f}")
    print(f"  exact load {rayleigh_load():.5f}")
    n_open = int(np.sum(final > 1.4))
    print(f"optimum: load {load(final):.5f}, {n_open} open cells")
    print(f"  mean gap of the open cells {final[:n_open].mean():.3f}")
    print(f"  {len(iterates) - 1} iterations, {evaluations} evaluations")
    print(f"  linear solves: adjoint {2 * evaluations}, ", end="")
    print(f"one-sided differences {(N_CELLS + 1) * evaluations}")
    for noise in (0.0, SOLVER_NOISE):
        errors = difference_errors(start, N_CELLS // 4, noise=noise)
        best = np.argmin(errors)
        print(f"solver noise {noise:g}: smallest difference error ", end="")
        print(f"{errors[best]:.1e} at step {STEPS[best]:.1e}")
    for g in (0.5, 2.0):
        step, slope = (off_design(p - 1, [g])[0] for p in (final, start))
        print(f"gap {g} x design: step {step:.3f}, taper {slope:.3f} of the best load")

    use_note_style()
    figures = {
        "adjoint_gradient.png": plot_gradient(start),
        "bearing_optimization.png": plot_optimization(start, final, iterates),
        "bearing_off_design.png": plot_off_design(start, final),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
