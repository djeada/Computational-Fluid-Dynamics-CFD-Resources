"""Draw the slug of fluid that passes a pipe section in a given time.

The cross-sectional area A = pi r^2 and the flow rate Q = A v are computed for the
mean velocity v. The slug that crosses the section in the time dt is v dt long, so
its volume divided by dt is the flow rate.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse, Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

PIPE_RADIUS = 0.1  # m
VELOCITY = 2.0  # mean velocity, m/s
SLUG_TIME = 0.25  # s, time during which the slug passes the section


def flow_rate(pipe_radius, velocity):
    """Return (area, Q) for a circular pipe and its mean velocity."""
    if pipe_radius <= 0:
        raise ValueError("the pipe radius must be positive")
    area = np.pi * pipe_radius**2  # m^2
    return area, area * velocity  # m^3/s


def plot_flow_rate(pipe_radius=PIPE_RADIUS, velocity=VELOCITY, duration=SLUG_TIME):
    """Return a figure of the pipe with the slug that passes in `duration`."""
    area, q = flow_rate(pipe_radius, velocity)
    slug = velocity * duration
    start, end = -0.35 * slug, 1.6 * slug
    r = pipe_radius
    depth = 0.45 * r  # width of the ellipses that suggest the circular section

    fig, ax = plt.subplots(figsize=(9, 3.6))
    pipe = {"facecolor": "#f0f0f0", "edgecolor": C.gray, "lw": 1.5}
    ax.add_patch(Rectangle((start, -r), end - start, 2 * r, **pipe | {"lw": 0}))
    for side in (-r, r):
        ax.plot([start, end], [side, side], color=C.gray, lw=1.5)
    for x in (start, end):
        ax.add_patch(Ellipse((x, 0), depth, 2 * r, **pipe))
    ax.add_patch(Rectangle((0, -r), slug, 2 * r, color=C.blue, alpha=0.3, lw=0))
    ax.add_patch(Ellipse((0, 0), depth, 2 * r, color=C.blue, alpha=0.3, lw=0))
    ax.add_patch(Ellipse((slug, 0), depth, 2 * r, fc="#9dc8f7", ec=C.blue, lw=1.5))
    arrow = {"arrowstyle": "->", "color": C.blue, "lw": 2.5}
    ax.annotate("", (0.75 * slug, 0), (0.25 * slug, 0), arrowprops=arrow)
    ax.text(0.5 * slug, 0.2 * r, f"v = {velocity:g} m/s", ha="center")
    size = {"arrowstyle": "<->", "color": C.orange, "lw": 1.8}
    ax.annotate("", (0, 1.35 * r), (slug, 1.35 * r), arrowprops=size)
    ax.text(
        0.5 * slug, 1.5 * r, rf"$v\,\Delta t$ = {slug:g} m in {duration:g} s",
        color=C.orange, ha="center",
    )  # fmt: skip
    ax.text(
        0.5 * (start + end), -1.8 * r,
        rf"$A = \pi r^2$ = {area:.4f} m$^2$      $Q = Av$ = {q:.4f} m$^3$/s",
        ha="center",
    )  # fmt: skip
    ax.set(xlim=(start - r, end + r), ylim=(-2.1 * r, 2.1 * r), aspect="equal")
    ax.axis("off")
    ax.set_title("What passes the section in a time $\\Delta t$ is a cylinder")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig = plot_flow_rate()
    finish_figures(
        {"flow_rate_pipe.png": fig}, output=args.output, show=not args.no_show
    )


if __name__ == "__main__":
    main()
