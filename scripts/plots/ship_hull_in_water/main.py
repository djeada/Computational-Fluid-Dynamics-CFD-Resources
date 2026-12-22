"""Side view of a ship hull and the waves it makes at three Froude numbers.

The waves are sinusoids that start with a crest at the bow. Their length is tied to
the ship speed by the deep-water dispersion relation (phase speed = ship speed); their
height is only illustrative.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # m/s^2
HULL_LENGTH = 10.0  # waterline length L, m
WAVE_LENGTHS = [4.0, 6.0, 10.0]  # free-surface wavelengths lambda, m
WAVE_AMPLITUDE = 0.25  # drawn height of the waves, m


def ship_speed_from_wavelength(wavelength, g=G):
    """Speed (m/s) of a ship whose transverse waves have ``wavelength`` (m).

    Deep-water gravity waves travel at c = sqrt(g lambda / 2 pi); steady ship
    waves move with the ship, so U = c.
    """
    return np.sqrt(g * wavelength / (2 * np.pi))


def froude_number(speed, length, g=G):
    """Length-based Froude number Fr = U / sqrt(g L)."""
    return speed / np.sqrt(g * length)


def draw_ship_hull_and_waves(
    hull_length=HULL_LENGTH, wavelengths=WAVE_LENGTHS, amplitude=WAVE_AMPLITUDE
):
    """Draw the hull with the waves it makes at the speed of each wavelength."""
    fig, axes = plt.subplots(len(wavelengths), 1, figsize=(9, 5.6), sharex=True)
    outline = hull_length * np.array([0.0, 0.0, 0.08, 0.2, 0.9, 1.0, 1.0])
    depth = np.array([0.55, 0.0, -0.5, -0.65, -0.65, -0.35, 0.55])
    for ax, wavelength in zip(axes, wavelengths):
        speed = ship_speed_from_wavelength(wavelength)
        fr = froude_number(speed, hull_length)
        x = np.linspace(0, 1.9 * hull_length, 600)
        # A crest at the bow, then transverse waves; the water ahead is calm.
        wave = amplitude * np.cos(2 * np.pi * x / wavelength)
        ax.fill_between([-3, 0], -1.4, 0, color=BLUES(0.15), lw=0)
        ax.fill_between(x, -1.4, wave, color=BLUES(0.15), lw=0)
        ax.fill(outline, depth, facecolor="#e9d8c8", edgecolor=C.gray, alpha=0.75)
        ax.plot([-3, 0], [0, 0], color=C.blue)
        ax.plot([0, 0], [0, amplitude], color=C.blue)
        ax.plot(x, wave, color=C.blue)
        ax.axhline(0, color=C.gray, ls="--", lw=0.8)
        ax.set_title(
            f"U = {speed:.1f} m/s, Fr = {fr:.2f}: "
            f"{hull_length / wavelength:.1f} waves along the hull",
            fontsize=12,
        )
        ax.set(xlim=(-3, 1.9 * hull_length), ylim=(-1.4, 1.0), yticks=[])
        ax.grid(False)
        ax.spines["left"].set_visible(False)
    axes[-1].set_xlabel("distance from the bow [m]  (heights exaggerated)")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    finish_figures(
        {"ship_hull_in_water.png": draw_ship_hull_and_waves()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
