"""Proper Orthogonal Decomposition (POD) of synthetic flow data via the SVD.

Builds a synthetic spatio-temporal field made of three separable structures,
subtracts the temporal mean, computes the thin SVD of the snapshot matrix and
plots the three leading spatial modes next to their temporal coefficients.
A second figure takes a matrix whose singular values are known and compares
them with those from the SVD and from the snapshot correlation matrix.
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
TEST_SHAPE = (1000, 33)  # points and snapshots of the accuracy test
SMALLEST_DECADE = -16  # its singular values run from 1 down to 10^-16
SEED = 0


def plot_modes_and_time_coeffs(
    pod: PODResult, x: np.ndarray, y: np.ndarray, t: np.ndarray, num_modes: int = 3
):
    """Plot the spatial modes (left) and their temporal coefficients (right)."""
    if not 1 <= num_modes <= len(pod.singular_values):
        raise ValueError("requested modes exceed the retained rank")
    modes = pod.modes[:, :num_modes].reshape(len(x), len(y), num_modes)
    return plot_pod_mode_pairs(x, y, t, modes, pod.coefficients[:num_modes])


def matrix_with_spectrum(singular_values, n_points=TEST_SHAPE[0], seed=SEED):
    """Random matrix L diag(s) V^T whose singular values are known exactly."""
    rng = np.random.default_rng(seed)
    n = len(singular_values)
    left = np.linalg.qr(rng.standard_normal((n_points, n)))[0]
    right = np.linalg.qr(rng.standard_normal((n, n)))[0]
    return left * singular_values @ right.T


def singular_values_by_route(matrix):
    """Singular values and unit left vectors by the SVD and by U^T U."""
    left, s_direct, _ = np.linalg.svd(matrix, full_matrices=False)
    values, vectors = np.linalg.eigh(matrix.T @ matrix)
    s_snapshot = np.sqrt(np.abs(values[::-1]))  # round-off can make them negative
    modes = matrix @ vectors[:, ::-1]
    return s_direct, left, s_snapshot, modes / np.linalg.norm(modes, axis=0)


def overlap(modes):
    """Largest |phi_i . phi_k| of every mode with the modes before it."""
    gram = np.abs(np.tril(modes.T @ modes, -1))
    return gram.max(axis=1)


def plot_accuracy():
    """Known singular values against the two computed sets."""
    exact = np.logspace(0, SMALLEST_DECADE, TEST_SHAPE[1])
    matrix = matrix_with_spectrum(exact)
    s_direct, left, s_snapshot, modes = singular_values_by_route(matrix)
    _, _, s_single, modes_single = singular_values_by_route(matrix.astype(np.float32))

    fig, (one, two) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    one.loglog(exact, exact, color=C.light, lw=6, label="exact")
    two.set(xscale="log", yscale="log")
    for s, phi, color, marker, name in (
        (s_direct, left, C.blue, "o", "SVD of the data"),
        (s_snapshot, modes, C.orange, "s", "snapshot matrix"),
        (s_single, modes_single, C.red, "^", "snapshot matrix, single precision"),
    ):
        one.plot(exact, s, marker, color=color, ms=5, label=name)
        two.plot(exact[1:], overlap(phi)[1:], marker, color=color, ms=5, label=name)
    for ax in (one, two):
        ax.set_xlabel(r"true $\sigma_i / \sigma_1$")
        ax.invert_xaxis()
    one.legend(loc="lower left", fontsize=11)
    one.set(ylabel="computed value", ylim=(1e-18, 10))
    one.set_title("Squaring the data hides small modes")
    two.set(ylabel="largest overlap with an earlier mode", ylim=(1e-18, 10))
    two.set_title("The modes stop being orthogonal")
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    use_note_style()
    data, x, y, t = generate_synthetic_data(N_SAMPLES, N_X, N_Y)
    pod = compute_pod(create_snapshot_matrix(data))

    for i, fraction in enumerate(pod.energy_fractions[:NUM_MODES], start=1):
        print(f"Mode {i}: {fraction:.2%} of the fluctuation energy")

    fig = plot_modes_and_time_coeffs(pod, x, y, t, num_modes=NUM_MODES)

    finish_figures(
        {"pod_modes.png": fig, "pod_accuracy.png": plot_accuracy()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
