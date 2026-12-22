"""Find the principal directions of correlated two-point velocity fluctuations.

The synthetic fluctuations u'_a and u'_b of the two-point POD example (a
large-scale motion shared by both probes plus a local motion at each probe)
are arranged as a 2 x M matrix, and the eigenvectors of the 2 x 2 sample
covariance matrix are computed. This is the two-point Proper Orthogonal
Decomposition (POD). Three figures are produced: the data cloud with the
eigenvectors drawn as arrows, the data projected onto each eigenvector, and
the variance along every direction, for the right data and for data in which
one probe has a calibration error.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Same signal model and seed as longitudinal_velocity_fluctuations_and_projections.
SEED = 0
N_SAMPLES = 10_000  # number of samples M
DT = 1.0e-3  # sampling interval [s]
TAU_SHARED = 10.0e-3  # correlation time of the shared large-scale motion [s]
TAU_LOCAL = 2.0e-3  # correlation time of the local small-scale motion [s]
VAR_SHARED = 2.8  # variance of the shared motion [m^2/s^2]
VAR_LOCAL = 2.2  # variance of the local motion at each probe [m^2/s^2]
MODE_COLORS = (C.blue, C.orange)
GAIN_ERROR = 3.0  # probe b reads this many times too high in the third figure


def ar1_process(n, dt, tau, variance, rng):
    """Stationary first-order autoregressive signal with correlation time tau."""
    r = np.exp(-dt / tau)
    kicks = rng.standard_normal(n) * np.sqrt(variance * (1.0 - r**2))
    signal = np.empty(n)
    signal[0] = rng.standard_normal() * np.sqrt(variance)
    for i in range(1, n):
        signal[i] = r * signal[i - 1] + kicks[i]
    return signal


def generate_fluctuations(n=N_SAMPLES, dt=DT, seed=SEED):
    """Return the 2 x n matrix of zero-mean fluctuations [u'_a; u'_b]."""
    rng = np.random.default_rng(seed)
    shared = ar1_process(n, dt, TAU_SHARED, VAR_SHARED, rng)
    local_a = ar1_process(n, dt, TAU_LOCAL, VAR_LOCAL, rng)
    local_b = ar1_process(n, dt, TAU_LOCAL, VAR_LOCAL, rng)
    data = np.vstack((shared + local_a, shared + local_b))
    return data - data.mean(axis=1, keepdims=True)


def principal_directions(data):
    """Return C, its eigenvalues (descending) and unit eigenvectors (columns).

    The sign of each eigenvector is fixed so that its first nonzero component
    is positive.
    """
    cov = data @ data.T / (data.shape[1] - 1)
    eigenvalues, eigenvectors = np.linalg.eigh(cov)  # symmetric matrix
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues, eigenvectors = eigenvalues[order], eigenvectors[:, order]
    eigenvectors *= np.where(eigenvectors[0] < 0, -1.0, 1.0)
    return cov, eigenvalues, eigenvectors


def variance_along(cov, angle):
    """Variance phi^T C phi along phi = (cos(angle), sin(angle)); vectorised."""
    phi = np.stack([np.cos(angle), np.sin(angle)])
    return np.einsum("i...,ij,j...->...", phi, cov, phi)


def draw_eigenvectors(ax, eigenvalues, eigenvectors):
    """Draw each eigenvector as an arrow of length 2 sqrt(eigenvalue)."""
    for k in range(2):
        tip = 2.0 * eigenvectors[:, k] * np.sqrt(eigenvalues[k])
        arrow = dict(arrowstyle="-|>", color=C.ink, lw=2.2, shrinkA=0, shrinkB=0)
        ax.annotate("", tip, (0, 0), arrowprops=arrow, zorder=5)
        ax.annotate(
            rf"$\phi_{k + 1}$",
            1.22 * tip,
            fontsize=16,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
            zorder=6,
        )


def format_axes(ax, title):
    ax.set_xlabel(r"$u'_a$  [m/s]")
    ax.set_ylabel(r"$u'_b$  [m/s]")
    ax.set_title(title)
    ax.set(xlim=(-10, 10), ylim=(-10, 10), aspect="equal")


def plot_raw_data_with_eigenvectors(data, eigenvalues, eigenvectors):
    fig, ax = plt.subplots(figsize=(6.5, 6.5), layout="constrained")
    ax.scatter(data[0], data[1], s=4, alpha=0.2, color=C.gray, lw=0)
    draw_eigenvectors(ax, eigenvalues, eigenvectors)
    format_axes(ax, "The modes are the axes of the cloud")
    return fig


def plot_projections_on_eigenvectors(data, eigenvalues, eigenvectors):
    fig, ax = plt.subplots(figsize=(6.5, 6.5), layout="constrained")
    ax.scatter(data[0], data[1], s=4, alpha=0.12, color=C.gray, lw=0)
    for k, color in enumerate(MODE_COLORS):
        ev = eigenvectors[:, k]
        coeff = ev @ data  # scalar projections a_kj = phi_k . u'_j
        points = np.outer(ev, coeff)  # projected points a_kj phi_k in the plane
        ax.scatter(
            *points,
            s=6,
            color=color,
            zorder=3,
            label=rf"on $\phi_{k + 1}$: variance {coeff.var(ddof=1):.2f} m$^2$/s$^2$",
        )
    draw_eigenvectors(ax, eigenvalues, eigenvectors)
    format_axes(ax, "Projected on its two axes")
    ax.legend(loc="lower left", markerscale=2.5, fontsize=11)
    return fig


def plot_variance_with_angle(data, gain=GAIN_ERROR):
    """Variance against direction, with and without a gain error at probe b."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    angle = np.linspace(-np.pi / 2, np.pi / 2, 721)
    cases = (
        (1.0, C.blue, "Calibrated probes: maximum near 45°"),
        (gain, C.red, f"Probe b reads {gain:g} times too high: the mode turns"),
    )
    for ax, (factor, color, title) in zip(axes, cases, strict=True):
        cov, values, vectors = principal_directions(data * [[1.0], [factor]])
        ax.plot(np.degrees(angle), variance_along(cov, angle), color=color)
        for k in range(2):
            theta = np.degrees(np.arctan2(vectors[1, k], vectors[0, k]))
            ax.plot(theta, values[k], "o", color=C.ink, ms=8, zorder=4)
            ax.annotate(
                rf"$\lambda_{k + 1} = {values[k]:.2f}$ at {theta:.1f}°",
                (theta, values[k]),
                (0, 14 if k == 0 else -18),
                textcoords="offset points",
                ha="center",
                va="center",
            )
        top = values[0]
        ax.set(
            xlabel="angle of the direction to the $u'_a$ axis  [degrees]",
            ylabel="variance  [m$^2$/s$^2$]",
            title=title,
            xticks=np.arange(-90, 91, 45),
            xlim=(-90, 105),
            ylim=(-0.12 * top + min(0.0, values[1]), 1.2 * top),
        )
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    use_note_style()
    data = generate_fluctuations()
    cov, eigenvalues, eigenvectors = principal_directions(data)
    print("Covariance matrix C (m^2/s^2):")
    print(np.array2string(cov, precision=3))
    fractions = eigenvalues / eigenvalues.sum()
    for k in range(2):
        angle = np.degrees(np.arctan2(eigenvectors[1, k], eigenvectors[0, k]))
        print(
            f"lambda_{k + 1} = {eigenvalues[k]:.3f} m^2/s^2 ({100 * fractions[k]:.1f} %),"
            f" phi_{k + 1} = {np.array2string(eigenvectors[:, k], precision=3)},"
            f" angle = {angle:.1f} deg"
        )

    _, wrong, phi = principal_directions(data * [[1.0], [GAIN_ERROR]])
    print(
        f"with probe b reading {GAIN_ERROR:g} times too high: phi_1 at"
        f" {np.degrees(np.arctan2(phi[1, 0], phi[0, 0])):.1f} deg,"
        f" {100 * wrong[0] / wrong.sum():.1f} % of the variance"
    )

    figures = {
        "eigenvector_projection_raw.png": plot_raw_data_with_eigenvectors(
            data, eigenvalues, eigenvectors
        ),
        "eigenvector_projection_projections.png": plot_projections_on_eigenvectors(
            data, eigenvalues, eigenvectors
        ),
        "eigenvector_projection_variance.png": plot_variance_with_angle(data),
    }

    finish_figures(
        figures,
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
