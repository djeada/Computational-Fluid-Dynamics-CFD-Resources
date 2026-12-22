"""Sketch boundary-layer growth, separation, and the recirculation region.

A kinematic model, not a solution of the boundary-layer equations: the velocity
profile at each station is a Pohlhausen quartic whose shape factor falls from the
flat-plate value to -12, where the wall shear vanishes, and beyond. The streamlines
follow from integrating the profiles, so the picture conserves mass exactly.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

X_START = -1.0  # leading edge of the drawn wall
X_SEP = 0.0  # separation point
X_END = 1.5  # end of the drawn separated region
LAMBDA_SEP = -12.0  # Pohlhausen shape factor with zero wall shear


def shape_factor(x):
    """Assumed shape factor: 0 at the leading edge, -12 at X_SEP, then lower."""
    s = (np.asarray(x, float) - X_START) / (X_SEP - X_START)
    return LAMBDA_SEP * s**1.5


def outer_speed(x):
    """Assumed outer speed, slowing down along the wall."""
    return 1.0 - 0.12 * (np.asarray(x, float) - X_START)


def boundary_layer_edge(x):
    """Assumed thickness: like a square root at first, faster after separation."""
    x = np.asarray(x, float)
    lift = np.maximum(x - X_SEP, 0)
    return 0.16 * np.sqrt(np.maximum(x - X_START, 0)) + 0.16 * lift**1.5


def velocity(eta, factor):
    """Pohlhausen profile u/U_e for 0 <= eta <= 1, and 1 outside."""
    e = np.minimum(eta, 1.0)
    return 2 * e - 2 * e**3 + e**4 + factor / 6 * e * (1 - e) ** 3


def wall_slope(factor):
    """d(u/U_e)/d(eta) at the wall; zero at the separation point."""
    return 2 + factor / 6


def stream_function(x, y):
    """Integral of u over height: contours are streamlines, 0 is the wall."""
    delta = np.maximum(boundary_layer_edge(x), 1e-9)
    eta = y / delta
    e = np.minimum(eta, 1.0)
    quartic = e**2 - e**4 / 2 + e**5 / 5
    correction = e**2 / 2 - e**3 + 3 * e**4 / 4 - e**5 / 5
    inner = quartic + shape_factor(x) / 6 * correction
    return outer_speed(x) * delta * (inner + np.maximum(eta - 1, 0))


def dividing_streamline(x):
    """Height at which the reversed and forward flow rates cancel."""
    y = np.linspace(1e-4, float(boundary_layer_edge(x)), 4000)
    psi = stream_function(x, y)
    return y[np.flatnonzero(psi > 0)[0]]


def make_figure():
    fig, ax = plt.subplots(figsize=(10, 4.8))
    x = np.linspace(X_START + 1e-3, X_END, 500)
    y = np.linspace(0, 0.8, 500)
    X, Y = np.meshgrid(x, y)
    psi = stream_function(X, Y)
    levels = np.concatenate(
        [[-0.02, -0.01], np.array([0.01, 0.04]), np.arange(0.1, 0.8, 0.07)]
    )
    ax.contour(X, Y, psi, levels, colors="#9dc8f7", linewidths=1.1, linestyles="solid")

    ax.plot(x, boundary_layer_edge(x), "--", color=C.gray, lw=1.3)
    ax.text(-0.97, 0.19, "edge of the layer", color=C.gray, size=10)
    bubble = np.linspace(X_SEP + 0.02, X_END, 120)
    top = np.array([dividing_streamline(s) for s in bubble])
    ax.fill_between(bubble, 0, top, color=C.orange, alpha=0.25, lw=0)
    ax.text(0.8, 0.025, "recirculation", color=C.ink, ha="center", size=10)

    for station in (-0.7, -0.3, X_SEP, 0.55, 1.05):
        height = np.linspace(0, 1.25 * float(boundary_layer_edge(station)), 120)
        eta = height / float(boundary_layer_edge(station))
        u = 0.2 * velocity(eta, float(shape_factor(station)))
        color = C.red if station == X_SEP else C.blue
        ax.plot([station, station], [0, height[-1]], color=color, lw=0.8)
        ax.plot(station + u, height, color=color, lw=2.2)

    ax.plot(X_SEP, 0, "o", color=C.red, ms=9, zorder=6, clip_on=False)
    ax.text(
        X_SEP,
        -0.075,
        "separation: no slope at the wall",
        color=C.red,
        ha="center",
        va="center",
    )
    ax.axhspan(-0.12, 0, color="#ebebeb", lw=0, zorder=0)
    ax.axhline(0, color=C.ink, lw=2.5)
    ax.set(
        xlabel="distance along the wall (schematic units)",
        ylabel="height",
        xlim=(X_START, X_END),
        ylim=(-0.12, 0.8),
        title="Schematic: rising pressure bends the profile until it runs backward",
    )
    ax.grid(False)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig = make_figure()
    finish_figures(
        {"flow_separation_boundary_layer.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
