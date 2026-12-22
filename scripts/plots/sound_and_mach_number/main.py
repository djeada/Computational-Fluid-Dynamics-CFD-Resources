"""Sound waves of a moving source and the errors of incompressible theory.

The figures show the wavefronts of a source at rest, below, at and above the
speed of sound, the geometry of a sonic boom, and how fast the density change and
the error of Bernoulli's equation grow with the Mach number.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats (air) [-]
BOOM_MACH = 1.5  # aircraft of the sonic-boom figure [-]
BOOM_HEIGHT = 3000.0  # its altitude [m]
BOOM_SOUND_SPEED = 340.0  # uniform speed of sound assumed there [m/s]


def density_rise(mach, gamma=GAMMA):
    """rho0/rho - 1: relative density rise when the stream is brought to rest."""
    ratio = 1 + 0.5 * (gamma - 1) * np.asarray(mach, dtype=float) ** 2
    return ratio ** (1 / (gamma - 1)) - 1


def pressure_factor(mach, gamma=GAMMA):
    """(p0 - p) / (rho V^2 / 2): stagnation pressure rise over Bernoulli's value."""
    m2 = np.asarray(mach, dtype=float) ** 2
    ratio = (1 + 0.5 * (gamma - 1) * m2) ** (gamma / (gamma - 1))
    return (ratio - 1) / (0.5 * gamma * m2)


def mach_angle(mach):
    """Half-angle of the Mach cone [rad]."""
    return np.arcsin(1 / mach)


def boom(mach=BOOM_MACH, height=BOOM_HEIGHT, sound_speed=BOOM_SOUND_SPEED):
    """Distance past the observer [m] and delay after overflight [s] of the boom."""
    distance = height * np.sqrt(mach**2 - 1)
    return distance, distance / (mach * sound_speed)


def plot_wavefronts():
    """Pulses sent out at equal intervals by a source moving to the right."""
    fig, axes = plt.subplots(2, 2, figsize=(9, 8.2))
    cases = (
        (0, "At rest"),
        (0.6, "M = 0.6"),
        (1, "M = 1"),
        (2, "M = 2: a cone of half-angle 30°"),
    )
    ages = np.arange(1, 7)  # time since each pulse was sent [pulse intervals]
    for ax, (mach, title) in zip(axes.ravel(), cases, strict=True):
        for age in ages:
            ax.add_patch(plt.Circle((-mach * age, 0), age, fill=False, ec=C.blue))
            ax.plot(-mach * age, 0, ".", color=C.gray, ms=5)
        ax.plot(0, 0, "o", color=C.red, ms=9, zorder=5)
        if mach > 1:
            angle = mach_angle(mach)
            for side in (-1, 1):
                ax.plot(
                    [0, -13 * np.cos(angle)], [0, side * 13 * np.sin(angle)],
                    color=C.orange,
                )  # fmt: skip
        if mach == 1:
            ax.axvline(0, color=C.orange)
        middle = (-13 - 0) / 2 if mach >= 1 else 0
        ax.set(xlim=(middle - 7.5, middle + 7.5), ylim=(-7.5, 7.5), aspect="equal")
        ax.set_title(title)
        ax.grid(False)
        ax.set(xticks=[], yticks=[])
        ax.spines[:].set_visible(False)
    fig.tight_layout()
    return fig


def plot_boom():
    """The Mach cone of a level supersonic flight reaches the ground observer."""
    distance, delay = boom()
    fig, ax = plt.subplots(figsize=(9, 4.4))
    km = 1e-3
    height = BOOM_HEIGHT * km
    ax.plot([-4, distance * km], [height, height], color=C.gray, ls="--", lw=1.2)
    ax.plot([0, distance * km], [0, height], color=C.orange, lw=2.5)
    ax.text(1.05, 1.32, "Mach cone", rotation=41.8, color=C.orange, ha="center")
    # The sound heard was sent out where the ray at right angles to the cone starts.
    emitted = -height * np.tan(mach_angle(BOOM_MACH))
    ax.annotate(
        "", (0, 0), (emitted, height),
        arrowprops={"arrowstyle": "-|>", "color": C.blue, "lw": 2, "mutation_scale": 18},
    )  # fmt: skip
    ax.plot(emitted, height, "o", color=C.blue, ms=8)
    ax.text(emitted, height + 0.2, "sound sent out here", ha="center", color=C.ink)
    ax.plot(distance * km, height, ">", color=C.red, ms=14)
    ax.text(
        distance * km, height + 0.2, f"aircraft, {delay:.1f} s after passing overhead",
        ha="center",
    )  # fmt: skip
    ax.plot([0, 0], [0, height], color=C.gray, ls=":", lw=1.2)
    ax.axhspan(-0.35, 0, color=C.light, lw=0)
    ax.plot(0, 0, "o", color=C.ink, ms=10, zorder=5)
    ax.text(0.2, -0.24, "observer hears the boom now")
    ax.set(
        xlabel="distance past the observer [km]",
        ylabel="altitude [km]",
        xlim=(-4, 5.4),
        ylim=(-0.35, 3.7),
        aspect="equal",
        title="M = 1.5 at 3 km: the boom trails 3.4 km behind the aircraft",
    )
    ax.grid(False)
    return fig


def plot_compressibility():
    """Density change and Bernoulli error against the Mach number."""
    mach = np.linspace(0.01, 1, 200)
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.plot(mach, 100 * density_rise(mach), color=C.blue, label="density rise")
    ax.plot(mach, 50 * mach**2, ":", color=C.blue, label=r"its estimate $M^2/2$")
    ax.plot(
        mach, 100 * (pressure_factor(mach) - 1), color=C.orange,
        label="pressure rise missed by Bernoulli",
    )  # fmt: skip
    ax.axvline(0.3, ymax=0.66, color=C.gray, ls="--", lw=1)
    ax.plot([0.3, 0.3], [100 * density_rise(0.3), 100 * pressure_factor(0.3) - 100],
            "o", color=C.ink, zorder=5)  # fmt: skip
    ax.text(0.31, 24, "M = 0.3: 4.6% and 2.3%", color=C.ink)
    ax.set(
        xlabel="Mach number M",
        ylabel="change at the stagnation point [%]",
        xlim=(0, 1),
        ylim=(0, 60),
        title="Compressibility sets in gently, then takes over",
    )
    ax.legend(loc="upper left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    distance, delay = boom()
    print(f"boom: aircraft {distance:.0f} m past the observer, {delay:.2f} s late")
    for mach in (0.1, 0.2, 0.3, 0.5):
        print(
            f"M = {mach}: density +{100 * density_rise(mach):.2f}%, "
            f"pressure rise / Bernoulli = {pressure_factor(mach):.4f}"
        )
    figures = {
        "sound_wavefronts.png": plot_wavefronts(),
        "sonic_boom.png": plot_boom(),
        "compressibility_error.png": plot_compressibility(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
