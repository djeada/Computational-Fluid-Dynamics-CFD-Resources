"""Picard iteration and Newton's method for the steady viscous Burgers equation.

Solves u u' = nu u'' on 0 < x < 1 with u(0) = 1 and u(1) = 0, whose exact
solution u = A tanh(A (1 - x) / (2 nu)) has a thin layer at x = 1. The equation
is discretised conservatively with central differences on N cells, and the
nonlinear algebraic system R(u) = 0 is solved by Picard iteration (lagging the
convecting velocity, with and without under-relaxation), by Newton's method,
by Newton's method with a backtracking line search, and by pseudo-transient
continuation. A one-unknown example, phi^2 + 3 phi - 3 = 0, shows the same linear and
quadratic convergence in numbers that can be checked by hand.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

VISCOSITY = 0.02  # nu (m^2/s, with u in m/s and x in m); layer thickness ~ 2 nu
N_CELLS = (
    64  # cell Peclet number u h / nu = 0.78 < 2, so central differences do not wiggle
)
U_LEFT, U_RIGHT = 1.0, 0.0  # Dirichlet values (m/s)
TOLERANCE = 1e-10  # converged when ||R||_2 < TOLERANCE
MAX_ITERATIONS = 200
UNDER_RELAXATION = 0.7  # alpha for under-relaxed Picard
HARD_GUESS_AMPLITUDE = -2.0  # u0 = 1 - x + a sin(pi x): reversed flow inside the domain
PSEUDO_TIME_STEP = 0.2  # initial pseudo-time step of pseudo-transient continuation (s)
ARMIJO = 1e-4  # sufficient-decrease constant of the line search
MIN_STEP = 1.0 / 1024  # smallest line-search step before the search is declared failed


SCALAR_ROOT = (np.sqrt(21.0) - 3.0) / 2.0  # root of phi^2 + 3 phi - 3 = 0


def scalar_newton(phi):
    """One Newton step for phi^2 + 3 phi - 3 = 0: linearise the square about phi."""
    return (3.0 + phi**2) / (3.0 + 2.0 * phi)


def scalar_picard(phi):
    """One Picard step: lag one factor of the square, phi_old * phi + 3 phi = 3."""
    return 3.0 / (3.0 + phi)


def scalar_iterates(step, start, n):
    """The start value followed by n iterates of a scalar map."""
    values = [start]
    for _ in range(n):
        values.append(step(values[-1]))
    return np.array(values)


def grid(n=N_CELLS):
    """Node coordinates and spacing of a uniform grid with n cells on [0, 1]."""
    return np.linspace(0.0, 1.0, n + 1), 1.0 / n


def exact_solution(x, nu=VISCOSITY):
    """u = A tanh(A (1 - x) / (2 nu)) with A tanh(A / (2 nu)) = 1 so that u(0) = 1."""
    a = brentq(lambda s: s * np.tanh(s / (2.0 * nu)) - 1.0, 0.5, 2.0)
    return a * np.tanh(a * (1.0 - x) / (2.0 * nu))


def linear_guess(x):
    """Straight line between the boundary values."""
    return U_LEFT + (U_RIGHT - U_LEFT) * x


def hard_guess(x, amplitude=HARD_GUESS_AMPLITUDE):
    """Initial guess with reversed flow in the interior: 1 - x + a sin(pi x)."""
    return linear_guess(x) + amplitude * np.sin(np.pi * x)


def residual(u, h, nu=VISCOSITY):
    """R_i = (u_{i+1}^2 - u_{i-1}^2) / (4h) - nu (u_{i+1} - 2u_i + u_{i-1}) / h^2."""
    r = np.zeros_like(u)
    r[1:-1] = (u[2:] ** 2 - u[:-2] ** 2) / (4.0 * h) - nu * (
        u[2:] - 2.0 * u[1:-1] + u[:-2]
    ) / h**2
    return r


def jacobian_bands(u, h, nu=VISCOSITY):
    """Tridiagonal Jacobian dR/du of the interior equations in solve_banded layout."""
    m = len(u) - 2
    ab = np.zeros((3, m))
    ab[0, 1:] = u[2:-1] / (2.0 * h) - nu / h**2  # dR_i / du_{i+1}
    ab[1, :] = 2.0 * nu / h**2  # dR_i / du_i
    ab[2, :-1] = -u[1:-2] / (2.0 * h) - nu / h**2  # dR_i / du_{i-1}
    return ab


def picard_bands(u, h, nu=VISCOSITY):
    """Matrix of the Picard system with the convecting velocity lagged at u."""
    m = len(u) - 2
    ab = np.zeros((3, m))
    ab[0, 1:] = u[2:-1] / (4.0 * h) - nu / h**2
    ab[1, :] = 2.0 * nu / h**2
    ab[2, :-1] = -u[1:-2] / (4.0 * h) - nu / h**2
    return ab


def picard(u0, h, alpha=1.0, nu=VISCOSITY, tol=TOLERANCE, max_iter=MAX_ITERATIONS):
    """Picard iteration A(u^k) u* = b(u^k), u^{k+1} = u^k + alpha (u* - u^k).

    Returns the final iterate, the list of iterates and the residual norms.
    """
    u = u0.copy()
    iterates, history = [u.copy()], [np.linalg.norm(residual(u, h, nu))]
    for _ in range(max_iter):
        rhs = np.zeros(len(u) - 2)
        rhs[0] = (u[0] / (4.0 * h) + nu / h**2) * u[0]  # known boundary value u_0
        rhs[-1] = -(u[-1] / (4.0 * h) - nu / h**2) * u[-1]  # known boundary value u_N
        u_star = solve_banded((1, 1), picard_bands(u, h, nu), rhs)
        u[1:-1] += alpha * (u_star - u[1:-1])
        iterates.append(u.copy())
        history.append(np.linalg.norm(residual(u, h, nu)))
        if history[-1] < tol or not history[-1] < 1e12:
            break
    return u, iterates, np.array(history)


def newton(
    u0,
    h,
    nu=VISCOSITY,
    line_search=False,
    pseudo_dt=None,
    tol=TOLERANCE,
    max_iter=MAX_ITERATIONS,
):
    """Newton's method J(u^k) du = -R(u^k), optionally globalised.

    ``line_search=True`` halves the step until ||R|| decreases sufficiently
    (Armijo) and stops if the step falls below MIN_STEP. ``pseudo_dt`` turns on
    pseudo-transient continuation: (I / dtau + J) du = -R with
    dtau = pseudo_dt ||R_0|| / ||R_k|| (switched evolution relaxation).
    Returns the final iterate, the list of iterates and the residual norms.
    """
    u = u0.copy()
    iterates, history = [u.copy()], [np.linalg.norm(residual(u, h, nu))]
    for _ in range(max_iter):
        r = residual(u, h, nu)
        ab = jacobian_bands(u, h, nu)
        if pseudo_dt is not None:
            ab[1, :] += history[-1] / (pseudo_dt * history[0])
        du = solve_banded((1, 1), ab, -r[1:-1])
        step = 1.0
        if line_search:
            while step >= MIN_STEP:
                trial = u.copy()
                trial[1:-1] += step * du
                if (
                    np.linalg.norm(residual(trial, h, nu))
                    <= (1 - ARMIJO * step) * history[-1]
                ):
                    break
                step *= 0.5
            else:
                break  # no acceptable step: the line search has failed
        u[1:-1] += step * du
        iterates.append(u.copy())
        history.append(np.linalg.norm(residual(u, h, nu)))
        if history[-1] < tol or not history[-1] < 1e12:
            break
    return u, iterates, np.array(history)


def error_sequence(iterates, converged):
    """Max-norm distance of each iterate from the converged discrete solution."""
    return np.array([np.max(np.abs(u - converged)) for u in iterates])


def convergence_order(errors, floor=1e-11):
    """Estimate q in e_{k+1} = C e_k^q from the last three errors above ``floor``."""
    e = errors[errors > floor]
    if len(e) < 3:
        raise ValueError("need at least three errors above the floor")
    return np.log(e[-1] / e[-2]) / np.log(e[-2] / e[-3])


def run():
    x, h = grid()
    u0 = linear_guess(x)
    results = {
        "Picard": picard(u0, h),
        rf"Picard, $\alpha$ = {UNDER_RELAXATION}": picard(
            u0, h, alpha=UNDER_RELAXATION
        ),
        "Newton": newton(u0, h),
    }
    ug = hard_guess(x)
    hard = {
        "Newton, full steps": newton(ug, h),
        "Newton + backtracking": newton(ug, h, line_search=True),
        "Pseudo-transient Newton": newton(ug, h, pseudo_dt=PSEUDO_TIME_STEP),
        rf"Picard, $\alpha$ = {UNDER_RELAXATION}": picard(
            ug, h, alpha=UNDER_RELAXATION
        ),
    }
    return x, h, results, hard


def plot_scalar():
    """Tangents that walk to the root, and the errors of both iterations."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    phi = np.linspace(0, 3.2, 200)
    left.plot(phi, phi**2 + 3 * phi - 3, color=C.blue)
    left.axhline(0, color=C.gray, lw=1)
    values = scalar_iterates(scalar_newton, 3.0, 3)
    for k, (old, new) in enumerate(zip(values[:-1], values[1:])):
        height = old**2 + 3 * old - 3
        left.plot([old, old], [0, height], ":", color=C.gray, lw=1.2)
        left.plot([old, new], [height, 0], color=C.orange, lw=1.6)
        left.plot(old, height, "o", color=C.orange)
        if k < 2:
            left.text(old + 0.04, -1.6, f"$\\varphi^{k}$ = {old:.3g}", color=C.gray)
    left.plot(SCALAR_ROOT, 0, "o", color=C.ink, ms=7)
    left.text(0.02, 2.2, "root 0.791", color=C.ink)
    left.set(
        xlabel=r"$\varphi$",
        ylabel=r"$\varphi^2 + 3\varphi - 3$",
        title="Newton follows the tangent",
        xlim=(-0.1, 3.7),
    )
    for step, name, color, marker in (
        (scalar_picard, "Picard", C.orange, "o"),
        (scalar_newton, "Newton", C.blue, "s"),
    ):
        n = 3 if name == "Newton" else 10
        error = np.abs(scalar_iterates(step, 1.0, n) - SCALAR_ROOT)
        right.semilogy(error, marker + "-", color=color, label=name)
    right.set(
        xlabel="iteration",
        ylabel="error",
        title="A straight line against a plunge",
        ylim=(1e-12, 1),
    )
    right.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_linear_guess(x, results):
    """How Newton builds the layer, and the residuals of the three iterations."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    u_newton, iterates, _ = results["Newton"]
    left.plot(x, iterates[0], "--", color=C.gray, lw=1.3, label="guess")
    left.plot(x, iterates[1], color=C.orange, label="1 step")
    left.plot(x, iterates[3], color=C.aqua, label="3 steps")
    left.plot(x, u_newton, color=C.blue, label="converged")
    fine = np.linspace(0, 1, 801)
    left.plot(fine, exact_solution(fine), ":", color=C.ink, lw=1.3, label="exact")
    left.set(xlabel="x [m]", ylabel="u [m/s]", title="Newton builds a thin layer")
    left.legend(fontsize=10, loc="lower left")
    for (name, (_, _, history)), color in zip(
        results.items(), (C.red, C.orange, C.blue)
    ):
        right.semilogy(history, "o-", color=color, ms=3, lw=1.5, label=name)
    right.axhline(TOLERANCE, color=C.gray, ls="--", lw=1)
    right.text(40, 2 * TOLERANCE, "converged below this line", color=C.gray, size=10)
    right.set(
        xlabel="iteration k",
        ylabel=r"residual norm $\Vert R\Vert_2$",
        title="7 iterations, 28 iterations, never",
        xlim=(-1, 80),
        ylim=(1e-14, 1e5),
    )
    right.legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def plot_hard_guess(x, hard):
    """A start from which Newton's own step is worse than useless."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    newton_iterates = hard["Newton, full steps"][1]
    ptc_iterates = hard["Pseudo-transient Newton"][1]
    left.plot(x, newton_iterates[0], "--", color=C.gray, lw=1.3, label="guess")
    left.plot(x, newton_iterates[1], color=C.red, label="full Newton, 1 step")
    left.plot(x, ptc_iterates[1], color=C.aqua, label="pseudo-transient, 1 step")
    left.plot(x, ptc_iterates[-1], color=C.blue, label="converged")
    left.set(xlabel="x [m]", ylabel="u [m/s]", title="The first step decides")
    left.legend(fontsize=10, loc="upper right")
    markers = ("o", "s", "^", "D")
    colors = (C.red, C.violet, C.aqua, C.orange)
    for (name, (_, _, history)), color, marker in zip(hard.items(), colors, markers):
        right.semilogy(history, marker + "-", color=color, ms=4, lw=1.5, label=name)
    right.axhline(TOLERANCE, color=C.gray, ls="--", lw=1)
    right.set(
        xlabel="iteration k",
        ylabel=r"residual norm $\Vert R\Vert_2$",
        title="Two failures and two rescues",
        xlim=(-1, 40),
        ylim=(1e-15, 1e17),
    )
    right.legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    for name, step in (("Newton", scalar_newton), ("Picard", scalar_picard)):
        values = scalar_iterates(step, 1.0, 3 if name == "Newton" else 6)
        print(f"scalar {name}:", " ".join(f"{v:.7f}" for v in values))

    x, _, results, hard = run()
    exact = exact_solution(x)
    u_ref = results["Newton"][0]
    print(
        f"nu = {VISCOSITY}, N = {N_CELLS}, max |u_h - u_exact| = {np.max(np.abs(u_ref - exact)):.3e}"
    )
    for label, group in (("linear guess", results), ("hard guess", hard)):
        for name, (u, iterates, hist) in group.items():
            status = "converged" if hist[-1] < TOLERANCE else "failed"
            plain = name.replace("$\\alpha$", "alpha")
            line = f"  {label:12s} {plain:28s} {len(hist) - 1:4d} iterations, final ||R|| = {hist[-1]:.2e} ({status})"
            if status == "converged" and label == "linear guess":
                e = error_sequence(iterates, u_ref)
                if "Newton" not in name:
                    tail = e[(e > 1e-9) & (e < 1e-3)]
                    rate = (tail[-1] / tail[0]) ** (1 / (len(tail) - 1))
                    line += f", mean error ratio per iteration {rate:.3f}"
            print(line)
    e_newton = error_sequence(results["Newton"][1], u_ref)
    print("  Newton errors:", " ".join(f"{v:.1e}" for v in e_newton[:-1]))

    jump = np.max(np.abs(hard["Newton, full steps"][1][1]))
    print(f"  first full Newton step from the hard guess: max |u| = {jump:.1f}")

    figures = {
        "scalar_linearization.png": plot_scalar(),
        "picard_vs_newton.png": plot_linear_guess(x, results),
        "newton_globalization.png": plot_hard_guess(x, hard),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
