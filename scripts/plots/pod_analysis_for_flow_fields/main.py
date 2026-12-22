"""Eigenvalue spectrum and energy content of POD modes of a synthetic flow field.

A 100 x 50 snapshot matrix (100 time instants, 50 spatial points) is built
from three travelling waves of decreasing amplitude plus seeded Gaussian
noise. After removing the temporal mean, POD is performed with the singular
value decomposition. The share of turbulent kinetic energy (TKE) in each of
the first ten modes is plotted twice: once as it should be, and once with the
mean flow left in the data. A second panel compares the energy a truncated
basis leaves out with the error it makes.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _numerics import compute_pod  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_SAMPLES = 100  # number of snapshots M (rows of the snapshot matrix)
N_POINTS = 50  # number of spatial points N (columns)
# Travelling waves a * sin(k x - w t): (amplitude [m/s], wavenumber [1/m], angular frequency [1/s])
WAVES = [(1.0, 1, 2), (0.5, 2, 5), (0.25, 3, 9)]
MEAN_VELOCITY = 1.0  # uniform mean velocity added to every snapshot [m/s]
NOISE_STD = 0.3  # standard deviation of the random fluctuations [m/s]
SEED = 42  # random seed
N_PLOT = 10  # number of modes to plot


def generate_snapshots(
    n_samples=N_SAMPLES, n_points=N_POINTS, noise_std=NOISE_STD, seed=SEED
):
    """Return the snapshot matrix, shape (n_samples, n_points)."""
    rng = np.random.default_rng(seed)
    x = np.linspace(0.0, 2.0 * np.pi, n_points, endpoint=False)
    t = np.linspace(0.0, 2.0 * np.pi, n_samples, endpoint=False)
    T, X = np.meshgrid(t, x, indexing="ij")
    data = np.full((n_samples, n_points), MEAN_VELOCITY)
    for amplitude, k, omega in WAVES:
        data += amplitude * np.sin(k * X - omega * T)
    data += noise_std * rng.standard_normal(data.shape)
    return data


def pod(data):
    """POD by SVD of the mean-subtracted snapshot matrix.

    Returns the eigenvalues lambda_i = sigma_i^2 / (M - 1), the spatial modes
    (rows) and the temporal coefficients (columns).
    """
    result = compute_pod(data.T)
    return result.eigenvalues, result.modes.T, result.coefficients.T


def raw_energy_fractions(data):
    """Energy shares when the mean flow is left in the snapshot matrix."""
    energy = np.linalg.svd(data, compute_uv=False) ** 2
    return energy / energy.sum()


def plot_spectrum(data, n_plot=N_PLOT):
    """Energy shares with and without mean removal; energy left out and error."""
    eigenvalues, _, _ = pod(data)
    share = eigenvalues / eigenvalues.sum()
    left_out = np.maximum(1.0 - np.cumsum(share), 0.0)
    modes = np.arange(1, n_plot + 1)

    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    left.bar(modes - 0.2, 100 * share[:n_plot], 0.4, color=C.blue, label="mean removed")
    left.bar(
        modes + 0.2,
        100 * raw_energy_fractions(data)[:n_plot],
        0.4,
        color=C.red,
        label="mean left in",
    )
    left.set(
        xticks=modes,
        xlabel="mode",
        ylabel="share of the energy  [%]",
        title="Left in, the mean becomes mode 1",
    )
    left.legend(loc="upper right")

    r = np.arange(0, n_plot + 1)
    left_out = np.concatenate([[1.0], left_out])[: n_plot + 1]
    right.plot(r, 100 * left_out, "o-", color=C.blue, label="energy left out")
    right.plot(r, 100 * np.sqrt(left_out), "s-", color=C.orange, label="rms error")
    right.set(
        xticks=r,
        ylim=(0, 105),
        xlabel="number of modes kept",
        ylabel="share of the fluctuation  [%]",
        title="Leave out 10% of the energy, err by 31%",
    )
    right.legend(loc="upper right")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    use_note_style()
    data = generate_snapshots()
    eigenvalues, _, _ = pod(data)
    tke = 100.0 * eigenvalues / eigenvalues.sum()
    for i in range(min(N_PLOT, len(eigenvalues))):
        print(
            f"mode {i + 1:2d}: lambda = {eigenvalues[i]:.4f}, TKE = {tke[i]:5.2f} %, "
            f"cumulative = {tke[: i + 1].sum():6.2f} %"
        )

    raw = raw_energy_fractions(data)
    print(f"mean not removed: mode 1 holds {100 * raw[0]:.1f} % of the total")

    fig = plot_spectrum(data)

    finish_figures(
        {"pod_analysis_for_flow_fields.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
