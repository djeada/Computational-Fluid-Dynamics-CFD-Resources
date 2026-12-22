"""Plot the one-seventh power-law velocity profile of a turbulent boundary layer.

Evaluates u / U_inf = (y / delta)^(1/7) for 0 <= y / delta <= 1, and compares the
same law in wall units, u+ = 8.74 (y+)^(1/7), with the viscous sublayer u+ = y+ and
the logarithmic law, which shows where the power law may be used.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_POINTS = 1000  # wall-normal samples (dense, because du/dy is infinite at the wall)
POWER = 1 / 7  # exponent of the power law
WALL_CONSTANT = 8.74  # u+ = 8.74 (y+)^(1/7)
KAPPA, LOG_CONSTANT = 0.41, 5.0  # u+ = ln(y+)/kappa + B


def power_law_profile(eta, power=POWER):
    """Velocity ratio u / U_inf as a function of eta = y / delta."""
    return eta**power


def power_law_plus(y_plus):
    return WALL_CONSTANT * y_plus**POWER


def log_law(y_plus):
    return np.log(y_plus) / KAPPA + LOG_CONSTANT


def plot_profile(eta, u_ratio):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.6))
    left.plot(u_ratio, eta, color=C.orange)
    left.axhline(1, ls="--", color=C.gray, lw=1)
    left.text(0.03, 1.02, r"edge of the layer, $y = \delta$", color=C.gray)
    for level in (0.1, 0.5):
        u = power_law_profile(level)
        left.plot(u, level, "o", color=C.ink, ms=6)
        left.text(u - 0.03, level + 0.02, f"{u:.2f}", ha="right")
    left.set(
        xlabel=r"velocity $u/U_\infty$",
        ylabel=r"wall distance $y/\delta$",
        xlim=(0, 1.05),
        ylim=(0, 1.1),
        title="Most of the speed is gained near the wall",
    )
    y = np.logspace(0, 3, 300)
    right.semilogx(y, power_law_plus(y), color=C.orange, label="1/7 power law")
    right.semilogx(y[y > 20], log_law(y[y > 20]), color=C.blue, label="logarithmic law")
    right.semilogx(y[y < 14], y[y < 14], color=C.aqua, label="viscous sublayer")
    right.set(
        xlabel=r"$y^+ = y\,u_\tau/\nu$",
        ylabel=r"$u^+ = u/u_\tau$",
        ylim=(0, 26),
        title="Good beyond $y^+ = 30$, wrong at the wall",
    )
    right.legend(loc="lower right", fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    eta = np.linspace(0, 1, N_POINTS)
    fig = plot_profile(eta, power_law_profile(eta))
    finish_figures(
        {"boundary_layer_velocity_profile.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
