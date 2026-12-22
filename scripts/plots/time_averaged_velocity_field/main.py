"""Average a synthetic turbulent velocity field along a homogeneous direction.

A longitudinal velocity field u(x, y) = U(y) + u'(x, y) is generated on a 200 x 60 grid
from a known mean profile and Gaussian fluctuations with a prescribed length scale. As
the statistics do not change along x, the average over x recovers the mean profile, with
an error set by the number of eddies in the field.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

X_RANGE = (1750.0, 1900.0)  # mm
Y_RANGE = (0.0, 60.0)  # mm
NX, NY = 200, 60
U_EDGE = 10.0  # mean velocity at the top of the field [m/s]
NOISE_STD = 1.0  # rms fluctuation away from the wall [m/s]
LENGTH_SCALE = 4.0  # integral length scale of the fluctuations [mm]
WALL_LAYER = 3.0  # distance over which the fluctuations grow from the wall [mm]
SEED = 0


def mean_profile(y):
    """The one-seventh power law, an empirical turbulent mean profile [m/s]."""
    return U_EDGE * (np.asarray(y) / Y_RANGE[1]) ** (1 / 7)


def fluctuation_rms(y, noise_std=NOISE_STD):
    """Rms fluctuation, zero at the wall because of the no-slip condition [m/s]."""
    return noise_std * np.tanh(np.asarray(y) / WALL_LAYER)


def smooth_noise(shape, dx, dy, rng, length_scale=LENGTH_SCALE):
    """Unit-variance Gaussian field with integral length ``length_scale``.

    Filtering white noise with a Gaussian of width s gives the correlation
    exp(-r^2 / (4 s^2)), whose integral is s sqrt(pi).
    """
    pad = 40
    field = rng.standard_normal((shape[0] + 2 * pad, shape[1] + 2 * pad))
    for axis, step in ((0, dy), (1, dx)):
        width = length_scale / np.sqrt(np.pi) / step
        field = gaussian_filter1d(field, width, axis=axis, truncate=6)
        field *= np.sqrt(2 * width * np.sqrt(np.pi))
    return field[pad:-pad, pad:-pad]


def synthetic_velocity_field(X, Y, rng, noise_std=NOISE_STD):
    """u(x, y) = U(y) + u'(x, y), with x and y in mm and u in m/s."""
    noise = smooth_noise(X.shape, X[0, 1] - X[0, 0], Y[1, 0] - Y[0, 0], rng)
    return mean_profile(Y) + fluctuation_rms(Y, noise_std) * noise


def streamwise_average(field):
    """Average a (ny, nx) field over x, returning the profile u_bar(y) of length ny."""
    return field.mean(axis=1)


def average_error(y, length=X_RANGE[1] - X_RANGE[0], noise_std=NOISE_STD):
    """Standard deviation of the x average, u_rms sqrt(2 L / length)."""
    return fluctuation_rms(y, noise_std) * np.sqrt(2 * LENGTH_SCALE / length)


def make_grid():
    return np.meshgrid(np.linspace(*X_RANGE, NX), np.linspace(*Y_RANGE, NY))


def plot_fields(seed=SEED):
    """The field, its fluctuation and the averaged profile; return the figure."""
    X, Y = make_grid()
    y = Y[:, 0]
    u = synthetic_velocity_field(X, Y, np.random.default_rng(seed))
    u_mean = streamwise_average(u)
    fig = plt.figure(figsize=(11, 6.2), layout="constrained")
    axes = fig.subplot_mosaic(
        [["field", "mean"], ["change", "mean"]], width_ratios=[2, 1]
    )
    limit = 3 * NOISE_STD
    panels = (
        ("field", u, BLUES, 0, 12, r"$u$ [m/s]", "One synthetic snapshot"),
        ("change", u - u_mean[:, None], "RdBu_r", -limit, limit, r"$u'$ [m/s]",
         "What is left after subtracting the average over x"),
    )  # fmt: skip
    for name, values, cmap, low, high, label, title in panels:
        ax = axes[name]
        image = ax.imshow(
            values, extent=[*X_RANGE, *Y_RANGE], origin="lower", aspect="auto",
            cmap=cmap, vmin=low, vmax=high, interpolation="bilinear",
        )  # fmt: skip
        fig.colorbar(image, ax=ax, label=label)
        ax.set(xlabel="x [mm]", ylabel="y [mm]", title=title)
        ax.grid(False)
    ax = axes["mean"]
    exact, band = mean_profile(y), 1.96 * average_error(y)
    ax.fill_betweenx(
        y, exact - band, exact + band, color=C.light, lw=0, label="95% band"
    )
    ax.plot(u[:, NX // 2], y, color=C.gray, lw=1, label="one column")
    ax.plot(u_mean, y, color=C.orange, label="average over x")
    ax.plot(exact, y, "--", color=C.blue, label="true mean")
    ax.set(xlabel="velocity [m/s]", ylabel="y [mm]", title="The average", ylim=Y_RANGE)
    ax.set_xlim(0, None)
    ax.legend(loc="upper left", fontsize=10)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    finish_figures(
        {"time_averaged_velocity_field.png": plot_fields()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
