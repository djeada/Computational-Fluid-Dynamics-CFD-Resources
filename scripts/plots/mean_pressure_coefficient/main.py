"""Compare mock experimental and CFD mean pressure coefficients along a centreline.

The data are synthetic. A smooth base curve C_P(x) is given a flat separation
plateau between x_sep and x_reat for the "experiment"; the "CFD SRS" curve has
a weaker plateau and small seeded noise. The plot mimics a validation figure in
which the simulation under-predicts the separation plateau.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 0
N_POINTS = 50
X_MIN, X_MAX = -1.0, 4.0  # streamwise extent (m)
X_SEP, X_REAT = 2.7, 3.5  # plateau start and end (m)
BLEND_WIDTH = 0.08  # smoothing length of the plateau edges (m)
CFD_PLATEAU_STRENGTH = 0.4  # fraction of the experimental plateau seen in CFD
CFD_NOISE = 0.01  # standard deviation of the CFD scatter


def base_cp(x):
    """Smooth mock pressure distribution without separation."""
    return -0.2 * np.sin(x) - 0.1 * np.cos(2 * x)


def plateau_weight(x):
    """Smooth indicator equal to ~1 on [X_SEP, X_REAT] and ~0 elsewhere."""
    rise = 1.0 / (1.0 + np.exp(-(x - X_SEP) / BLEND_WIDTH))
    fall = 1.0 / (1.0 + np.exp(-(X_REAT - x) / BLEND_WIDTH))
    return rise * fall


def mock_cp(x, plateau_strength, noise, rng):
    """Base curve blended towards the constant C_P(X_SEP) inside the plateau."""
    w = plateau_strength * plateau_weight(x)
    cp = (1.0 - w) * base_cp(x) + w * base_cp(X_SEP)
    return cp + noise * rng.normal(size=x.size)


def make_figure(seed=SEED):
    rng = np.random.default_rng(seed)
    x = np.linspace(X_MIN, X_MAX, N_POINTS)
    exp = mock_cp(x, 1.0, 0.0, rng)
    cfd = mock_cp(x, CFD_PLATEAU_STRENGTH, CFD_NOISE, rng)

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.axvspan(X_SEP, X_REAT, color=C.light, alpha=0.5, lw=0)
    ax.plot(x, exp, "o-", ms=4, label="mock experiment", color=C.blue)
    ax.plot(x, cfd, "s-", ms=4, label="mock simulation (SRS)", color=C.orange)
    middle = 0.5 * (X_SEP + X_REAT)
    ax.text(middle, 0.13, "separated\nregion", color=C.gray, ha="center")
    ax.set(
        xlabel="position along the vehicle x [m]",
        ylabel="mean pressure coefficient $C_P$",
        title="Synthetic data: the simulation recovers pressure too early",
    )
    ax.legend(loc="upper center")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    use_note_style()
    fig = make_figure()

    finish_figures(
        {"mean_pressure_coefficient.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
