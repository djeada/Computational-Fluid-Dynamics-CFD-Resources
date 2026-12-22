"""Bring six simulation images to one size for the gallery in README.md.

Run after regenerating a simulation image: python assets/readme/make_gallery.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
NAMES = [
    "supersonic_forward_facing_step",
    "rayleigh_taylor_instability",
    "sph_dam_break",
    "point_vortex_leapfrogging",
    "mach_cone_moving_source",
    "double_gyre_chaotic_mixing",
]


def main():
    for name in NAMES:
        (source,) = (ROOT / "scripts/simulations" / name).glob("*.png")
        fig, ax = plt.subplots(figsize=(6.4, 6), facecolor="black")
        ax.imshow(plt.imread(source), interpolation="lanczos")
        ax.axis("off")
        fig.subplots_adjust(0.01, 0.01, 0.99, 0.99)
        fig.savefig(Path(__file__).with_name(f"{name}.png"), dpi=100, facecolor="black")
        plt.close(fig)


if __name__ == "__main__":
    main()
