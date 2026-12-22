"""Compare normalised laminar and turbulent boundary-layer velocity profiles.

The laminar profile is the quadratic (Pohlhausen-type) approximation
u/U = 2 eta - eta^2 and the turbulent profile is the empirical 1/7 power law
u/U = eta^(1/7), both plotted against eta = y / delta. The second panel shows the
momentum flux (u/U)^2 near the wall.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_POINTS = 400


def laminar_profile(eta):
    """Quadratic laminar approximation u/U_inf = 2 eta - eta^2."""
    return 2 * eta - eta**2


def turbulent_profile(eta):
    """One-seventh power law u/U_inf = eta^(1/7)."""
    return eta ** (1 / 7)


def make_figure(n_points=N_POINTS):
    eta = np.linspace(0, 1, n_points) ** 3  # y / delta, clustered at the wall
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    cases = [
        (laminar_profile, C.blue, "laminar (quadratic)"),
        (turbulent_profile, C.orange, "turbulent (1/7 power law)"),
    ]
    for profile, color, label in cases:
        u = profile(eta)
        left.plot(u, eta, color=color, label=label)
        right.plot(u**2, eta, color=color)
        right.fill_betweenx(eta, 0, u**2, color=color, alpha=0.12, lw=0)
    left.set(
        xlabel=r"velocity $u/U_\infty$",
        ylabel=r"wall distance $y/\delta$",
        xlim=(0, 1.02),
        ylim=(0, 1),
        title="The turbulent profile is fuller",
    )
    right.set(
        xlabel=r"momentum flux $(u/U_\infty)^2$",
        xlim=(0, 1.02),
        title="It has more momentum near the wall",
    )
    left.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig = make_figure()
    finish_figures(
        {"laminar_vs_turbulent_boundary_layer.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
