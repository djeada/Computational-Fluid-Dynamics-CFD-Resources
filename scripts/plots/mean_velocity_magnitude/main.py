"""Compare a mock experimental profile with a mock CFD scale-resolving simulation.

Plots the normalised mean velocity magnitude |U|/U0 along an under-body
centreline, the kind of line plot used to validate CFD predictions against
wind-tunnel measurements. Both data sets are synthetic: the "experiment" is an
exponentially damped sine and the "CFD SRS" curve adds seeded Gaussian noise.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_POINTS = 50  # number of sample points along the line [-]
X_MAX = 6.0  # length of the sampling line [m]
DECAY_RATE = 0.2  # decay rate of the mock profile [1/m]
OFFSET = 0.75  # mean level of the mock profile [-]
NOISE_STD = 0.05  # standard deviation of the synthetic CFD deviation [-]
SEED = 0  # random seed for the synthetic CFD deviation


def generate_data(n_points=N_POINTS, x_max=X_MAX, noise_std=NOISE_STD, seed=SEED):
    """Return the line coordinate and the mock experimental and CFD profiles."""
    rng = np.random.default_rng(seed)
    x = np.linspace(0.0, x_max, n_points)
    exp = np.exp(-DECAY_RATE * x) * np.sin(x) + OFFSET
    cfd = exp + noise_std * rng.normal(size=x.size)
    return x, exp, cfd


def plot_profiles(x, exp, cfd, noise_std=NOISE_STD):
    """Plot both profiles and their difference; return the figure."""
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(9, 6), sharex=True, height_ratios=[2.4, 1]
    )
    top.plot(x, exp, "o", color=C.blue, mfc="white", label='mock "experiment"')
    top.plot(x, cfd, color=C.orange, label='mock "CFD"')
    top.set(
        ylabel=r"$|\overline{\mathbf{u}}|/U_0$",
        title="Layout of a validation plot (both data sets are synthetic)",
    )
    top.legend()
    difference = cfd - exp
    bottom.axhspan(-2 * noise_std, 2 * noise_std, color=C.light, alpha=0.5, lw=0)
    bottom.axhline(0, color=C.gray, lw=1)
    bottom.plot(x, difference, "o", color=C.red, ms=5)
    rms = np.sqrt(np.mean(difference**2))
    bottom.set(
        xlabel="distance along the line [m]",
        ylabel="difference",
        ylim=(-3.5 * noise_std, 3.5 * noise_std),
        title=rf"Difference, rms {rms:.3f}; band: $\pm 2$ prescribed standard deviations",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    x, exp, cfd = generate_data()
    rms = np.sqrt(np.mean((cfd - exp) ** 2))
    print(f"RMS difference between the two mock profiles: {rms:.4f}")

    fig = plot_profiles(x, exp, cfd)

    finish_figures(
        {"mean_velocity_magnitude.png": fig}, output=args.output, show=not args.no_show
    )


if __name__ == "__main__":
    main()
