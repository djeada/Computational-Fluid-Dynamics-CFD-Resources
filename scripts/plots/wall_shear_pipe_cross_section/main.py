"""Show the velocity and the shear stress across a pipe in laminar flow.

A lengthwise cut through the pipe with velocity arrows from the Hagen-Poiseuille
profile u(r) = u_max (1 - (r/R)^2), next to the shear stress mu |du/dr|, which grows
linearly from zero on the axis to its largest value at the wall.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

PIPE_RADIUS = 0.01  # m
MAX_VELOCITY = 1.0  # centreline velocity [m/s]
VISCOSITY = 0.1  # an oil [Pa s]


def poiseuille_velocity(r, pipe_radius, max_velocity):
    """Axial velocity of fully developed laminar pipe flow at radius r."""
    return max_velocity * (1 - (r / pipe_radius) ** 2)


def shear_stress(r, pipe_radius, max_velocity, viscosity=VISCOSITY):
    """Magnitude of the shear stress mu |du/dr| at radius r [Pa]."""
    return 2 * viscosity * max_velocity * np.abs(r) / pipe_radius**2


def plot_wall_shear(
    pipe_radius=PIPE_RADIUS, max_velocity=MAX_VELOCITY, viscosity=VISCOSITY, n_radii=11
):
    """Draw the velocity and shear profiles side by side and return the figure."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    r = np.linspace(-pipe_radius, pipe_radius, 201)
    left.plot(poiseuille_velocity(r, pipe_radius, max_velocity), 1e3 * r, color=C.blue)
    for y in np.linspace(-pipe_radius, pipe_radius, n_radii)[1:-1]:
        speed = poiseuille_velocity(y, pipe_radius, max_velocity)
        arrow = {
            "arrowstyle": "->",
            "color": C.blue,
            "lw": 1.5,
            "shrinkA": 0,
            "shrinkB": 0,
        }
        left.annotate("", (speed, 1e3 * y), (0, 1e3 * y), arrowprops=arrow)
    stress = shear_stress(r, pipe_radius, max_velocity, viscosity)
    right.plot(stress, 1e3 * r, color=C.orange)
    right.fill_betweenx(1e3 * r, 0, stress, color=C.orange, alpha=0.12, lw=0)
    right.annotate(
        f"at the wall\n{stress[-1]:.0f} Pa", (stress[-1], 1e3 * pipe_radius),
        (0.55 * stress[-1], 0.86 * 1e3 * pipe_radius), color=C.orange, va="top", ha="right",
        arrowprops={"arrowstyle": "->", "color": C.orange},
    )  # fmt: skip
    half = 1e3 * pipe_radius
    for ax in (left, right):
        for side in (-1, 1):
            ax.axhspan(side * half, side * 1.12 * half, color=C.light, lw=0)
            ax.axhline(side * half, color=C.ink, lw=2)
        ax.set_ylim(-1.12 * half, 1.12 * half)
    left.set(
        xlabel="velocity [m/s]",
        ylabel="distance from the axis [mm]",
        xlim=(0, 1.1 * max_velocity),
        title="Velocity: zero at the wall",
    )
    right.set(
        xlabel="shear stress [Pa]", xlim=(0, None), title="Shear: zero on the axis"
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig = plot_wall_shear()
    finish_figures(
        {"wall_shear_pipe_cross_section.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
