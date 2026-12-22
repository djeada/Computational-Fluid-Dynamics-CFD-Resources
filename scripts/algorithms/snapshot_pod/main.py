"""Snapshot Proper Orthogonal Decomposition (POD) of synthetic flow data.

Builds a synthetic spatio-temporal field made of three separable structures,
subtracts the temporal mean, solves the eigenvalue problem of the temporal
correlation matrix C_s, recovers the spatial modes by projection and plots the
three leading modes next to their temporal coefficients. A second figure
shows how the choice of snapshots changes the POD of a travelling wave.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _numerics import (  # noqa: E402
    PODResult,
    compute_pod,
    create_snapshot_matrix,
    generate_synthetic_data,
)
from _plotting import C, plot_pod_mode_pairs, use_note_style  # noqa: E402

N_SAMPLES = 100  # number of time snapshots
N_X = 50  # number of spatial points in x
N_Y = 30  # number of spatial points in y
NUM_MODES = 3  # modes to plot
# Travelling wave cos(kx - omega t) on one wavelength, for the sampling figure.
N_WAVE = 64  # points per wavelength
M_WAVE = 200  # snapshots
CLUSTER = (0.8, 0.1)  # 80 % of the snapshots fall in the first tenth of a period


def plot_snapshot_modes_and_time_coeffs(
    pod: PODResult, x: np.ndarray, y: np.ndarray, t: np.ndarray, num_modes: int = 3
):
    """Plot the spatial modes (left) and their temporal coefficients (right)."""
    if not 1 <= num_modes <= len(pod.singular_values):
        raise ValueError("requested modes exceed the retained rank")
    modes = pod.modes[:, :num_modes].reshape(len(x), len(y), num_modes)
    return plot_pod_mode_pairs(x, y, t, modes, pod.coefficients[:num_modes])


def wave_snapshots(phases, n_points=N_WAVE):
    """Snapshots cos(kx - phase) of a travelling wave, one per column."""
    kx = 2.0 * np.pi * np.arange(n_points) / n_points
    return np.cos(kx[:, None] - np.asarray(phases)[None, :])


def weighted_snapshot_energies(snapshots, weights):
    """Energy fractions when snapshot j represents the share weights[j] of time.

    Weighted mean, then the eigenvalues of sqrt(w_j w_l) (u'_j, u'_l).
    """
    weights = np.asarray(weights, dtype=float) / np.sum(weights)
    centered = snapshots - snapshots @ weights[:, None]
    scaled = centered * np.sqrt(weights)
    values = np.linalg.eigvalsh(scaled.T @ scaled)[::-1]
    return values / values.sum()


def clustered_phases(n=M_WAVE, cluster=CLUSTER):
    """Phases over one period with most snapshots in its first part.

    Also returns the time each snapshot represents, as a fraction of a period.
    """
    share, part = cluster
    dense = round(share * n)
    sparse = n - dense
    first = part * (np.arange(dense) + 0.5) / dense
    rest = part + (1.0 - part) * (np.arange(sparse) + 0.5) / sparse
    duration = np.r_[
        np.full(dense, part / dense), np.full(sparse, (1.0 - part) / sparse)
    ]
    return 2.0 * np.pi * np.r_[first, rest], duration


def first_mode_share(record_length):
    """Energy share of mode 1 for a record of so many periods of the wave."""
    phases = 2.0 * np.pi * record_length * np.arange(M_WAVE) / M_WAVE
    return compute_pod(wave_snapshots(phases), "snapshot").energy_fractions[0]


def plot_sampling():
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    lengths = np.linspace(0.05, 4.0, 159)
    left.axhline(50, color=C.gray, ls="--", lw=1.5)
    left.text(4.0, 48.5, "exact: 50%", color=C.gray, ha="right", va="top")
    left.plot(lengths, [100 * first_mode_share(n) for n in lengths], color=C.blue)
    left.set(
        ylim=(40, 102),
        xlabel="length of the record  [periods]",
        ylabel="energy in mode 1  [%]",
        title="A short record makes one mode look enough",
    )
    phases, duration = clustered_phases()
    snapshots = wave_snapshots(phases)
    cases = (
        ("all snapshots equal", np.ones(M_WAVE), C.red, -0.2),
        ("weighted by time", duration, C.blue, 0.2),
    )
    for name, weights, color, shift in cases:
        share = 100 * weighted_snapshot_energies(snapshots, weights)[:2]
        bars = right.bar(np.array([1, 2]) + shift, share, 0.38, color=color, label=name)
        right.bar_label(bars, fmt="%.1f%%", padding=3)
    right.set(
        xticks=[1, 2],
        ylim=(0, 100),
        xlabel="mode",
        ylabel="share of the energy  [%]",
        title="80% of the snapshots in a tenth of the period",
    )
    right.legend(loc="upper right")
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    use_note_style()
    data, x, y, t = generate_synthetic_data(N_SAMPLES, N_X, N_Y)
    pod = compute_pod(create_snapshot_matrix(data), method="snapshot")

    for i, fraction in enumerate(pod.energy_fractions[:NUM_MODES], start=1):
        print(f"Mode {i}: {fraction:.2%} of the fluctuation energy")

    fig = plot_snapshot_modes_and_time_coeffs(pod, x, y, t, num_modes=NUM_MODES)

    for length in (0.25, 0.5, 1.0):
        print(
            f"Travelling wave, record of {length:g} periods:"
            f" mode 1 holds {first_mode_share(length):.1%}"
        )
    phases, duration = clustered_phases()
    for name, weights in (("equal", np.ones(M_WAVE)), ("time", duration)):
        share = weighted_snapshot_energies(wave_snapshots(phases), weights)
        print(f"Clustered snapshots, {name} weights: {share[0]:.1%}, {share[1]:.1%}")

    finish_figures(
        {"snapshot_pod_modes.png": fig, "snapshot_sampling.png": plot_sampling()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
