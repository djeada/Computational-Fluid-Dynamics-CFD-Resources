"""Compare a finite-difference solution of du/dx + u = 0 with the exact solution e^{-x}.

The ODE du/dx + u = 0 on 0 <= x <= 1 with u(0) = 1 is discretised with the
first-order backward difference (u_i - u_{i-1}) / dx + u_i = 0, which gives
u_i = u_{i-1} / (1 + dx). With the default 4 grid points (dx = 1/3) this
reproduces the values 1, 3/4, 9/16, 27/64 used in the notes. The top panel
compares the discrete and exact solutions; the bottom panel shows the
pointwise error.

A second figure marches the same equation further with two second-order
formulas. The one-sided formula is stable; the central one is just as accurate
per step but carries a growing sawtooth that takes over.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

X_END = 1.0  # right end of the domain [-]
U0 = 1.0  # boundary value u(0) [-]
N_POINTS = 4  # number of grid points, including both ends (dx = 1/3)


def exact_solution(x):
    """Exact solution u(x) = u0 * exp(-x)."""
    return U0 * np.exp(-x)


def solve_backward_difference(n_points=N_POINTS, x_end=X_END, u0=U0):
    """March (u_i - u_{i-1}) / dx + u_i = 0 from x = 0 and return x_i and u_i."""
    x = np.linspace(0.0, x_end, n_points)
    dx = x[1] - x[0]
    u = np.empty(n_points)
    u[0] = u0
    for i in range(1, n_points):
        u[i] = u[i - 1] / (1.0 + dx)
    return x, u


def solve_second_order(n_points, x_end=X_END, u0=U0):
    """March (3 u_i - 4 u_{i-1} + u_{i-2}) / (2 dx) + u_i = 0; u_1 is exact."""
    x = np.linspace(0.0, x_end, n_points)
    dx = x[1] - x[0]
    u = np.empty(n_points)
    u[:2] = u0 * np.exp(-x[:2])
    for i in range(2, n_points):
        u[i] = (4.0 * u[i - 1] - u[i - 2]) / (3.0 + 2.0 * dx)
    return x, u


def solve_central_difference(n_points, x_end=X_END, u0=U0):
    """March (u_{i+1} - u_{i-1}) / (2 dx) + u_i = 0; u_1 is exact."""
    x = np.linspace(0.0, x_end, n_points)
    dx = x[1] - x[0]
    u = np.empty(n_points)
    u[:2] = u0 * np.exp(-x[:2])
    for i in range(1, n_points - 1):
        u[i + 1] = u[i - 1] - 2.0 * dx * u[i]
    return x, u


def plot_comparison(x, u_num, error):
    """Plot the exact and discrete solutions and the pointwise error."""
    x_fine = np.linspace(0.0, X_END, 100)
    fig, (ax, ax_err) = plt.subplots(
        2, 1, figsize=(7, 6.5), sharex=True, gridspec_kw={"height_ratios": [2.5, 1]}
    )
    ax.plot(x_fine, exact_solution(x_fine), label="exact, $e^{-x}$", color=C.blue)
    label = f"backward difference, {len(x)} points"
    ax.plot(x, u_num, "o-", label=label, color=C.orange)
    ax.set(ylabel="u [-]", title="The backward difference decays too slowly")
    ax.legend()

    ax_err.axhline(0.0, color=C.gray, lw=0.8)
    ax_err.plot(x, error, "o-", color=C.red)
    ax_err.set(xlabel="x [-]", ylabel=r"$u(x_i) - u_i$ [-]")
    fig.tight_layout()
    return fig


def plot_long_march(dx=0.25, x_end=6.0):
    """Two second-order formulas on the same long interval."""
    n_points = round(x_end / dx) + 1
    x_fine = np.linspace(0.0, x_end, 200)
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.plot(x_fine, exact_solution(x_fine), color=C.blue, label="exact, $e^{-x}$")
    ax.plot(
        *solve_second_order(n_points, x_end),
        "o",
        color=C.orange,
        label="one-sided, second order",
    )
    ax.plot(
        *solve_central_difference(n_points, x_end),
        "o-",
        color=C.red,
        lw=1.2,
        label="central, second order",
    )
    ax.set(
        xlabel="x [-]",
        ylabel="u [-]",
        title=f"Same order, very different fate (dx = {dx})",
    )
    ax.legend(loc="upper right")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument(
        "--points",
        type=int,
        default=N_POINTS,
        help=f"number of grid points (default {N_POINTS}, dx = 1/3)",
    )
    args = parser.parse_args(argv)
    if args.points < 2:
        parser.error("--points must be at least 2")

    use_note_style()
    x, u_num = solve_backward_difference(args.points)
    u_exact = exact_solution(x)
    error = u_exact - u_num

    print(f"{'x':>8} {'u_num':>10} {'u_exact':>10} {'error':>10} {'rel. err %':>10}")
    for xi, ui, ue, ei in zip(x, u_num, u_exact, error):
        print(f"{xi:8.4f} {ui:10.6f} {ue:10.6f} {ei:10.6f} {100 * abs(ei) / ue:10.2f}")

    print("Error u_i - exp(-x) at x = 1:")
    for n in (4, 7, 13, 25, 49):
        first = solve_backward_difference(n)[1][-1] - exact_solution(1.0)
        second = solve_second_order(n)[1][-1] - exact_solution(1.0)
        print(f"  dx = 1/{n - 1:<3d} first order {first:.2e}  second {second:.2e}")

    finish_figures(
        {
            "numerical_vs_exact_solution.png": plot_comparison(x, u_num, error),
            "numerical_vs_exact_long_march.png": plot_long_march(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
