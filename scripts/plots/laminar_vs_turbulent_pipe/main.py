"""Plot laminar and turbulent velocity profiles in a pipe at equal flow rate.

The laminar profile is the Hagen-Poiseuille parabola u = u_max (1 - (r/R)^2)
and the turbulent profile is the empirical 1/7 power law
u = u_max (1 - r/R)^(1/7). The centreline velocities are chosen so that both
profiles have the same mean velocity, and the second panel shows the share of the
flow carried inside each radius.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

PIPE_RADIUS = 1.0  # R (length units)
MEAN_TO_MAX = {"laminar": 1 / 2, "turbulent": 49 / 60}  # mean over centreline speed


def laminar_profile(r, pipe_radius, max_velocity):
    """Hagen-Poiseuille profile u_max (1 - (r/R)^2)."""
    return max_velocity * (1 - (np.abs(r) / pipe_radius) ** 2)


def turbulent_profile(r, pipe_radius, max_velocity):
    """One-seventh power law u_max (1 - r/R)^(1/7)."""
    return max_velocity * (1 - np.abs(r) / pipe_radius) ** (1 / 7)


def flow_share(s, regime):
    """Fraction of the flow rate carried inside r = s R (exact integrals)."""
    s = np.asarray(s, float)
    if regime == "laminar":
        return 2 * s**2 - s**4
    w = 1 - s  # distance from the wall
    return 1 - (120 / 49) * (7 / 8 * w ** (8 / 7) - 7 / 15 * w ** (15 / 7))


def plot_laminar_vs_turbulent(pipe_radius=PIPE_RADIUS, mean_velocity=1.0):
    """Return a two-panel figure of the profiles and of the flow they carry."""
    r = pipe_radius * np.sin(np.linspace(-np.pi / 2, np.pi / 2, 601))
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.6))
    cases = [
        ("laminar", laminar_profile, C.blue),
        ("turbulent", turbulent_profile, C.orange),
    ]
    s = np.linspace(0, 1, 300)
    for regime, profile, color in cases:
        u = profile(r, pipe_radius, mean_velocity / MEAN_TO_MAX[regime])
        left.plot(u / mean_velocity, r / pipe_radius, color=color, label=regime)
        right.plot(s, flow_share(s, regime), color=color, label=regime)
    left.axvline(1, color=C.gray, lw=1, ls="--")
    left.text(1.03, -0.1, "mean", color=C.gray)
    left.set(
        xlabel="velocity / mean velocity",
        ylabel="radius r/R",
        xlim=(0, 2.1),
        ylim=(-1, 1),
        title="Same flow rate, different profile",
    )
    right.set(
        xlabel="radius r/R",
        ylabel="share of the flow inside r",
        xlim=(0, 1),
        ylim=(0, 1.02),
        title="Turbulence uses the outer ring more",
    )
    left.legend(loc="upper right", fontsize=10)
    right.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig = plot_laminar_vs_turbulent()
    finish_figures(
        {"laminar_vs_turbulent_pipe.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
