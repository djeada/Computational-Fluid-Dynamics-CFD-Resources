"""Generate and plot noisy synthetic boundary-layer velocity data.

Builds a square-root velocity profile U0 = U_inf sqrt(y / delta) that reaches
the free-stream value at y = delta, adds Gaussian noise to the streamwise
component, writes the samples to a CSV file and plots the velocity components
against the wall-normal coordinate.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

U_INF = 1.0  # free-stream velocity (m/s)
DELTA = 0.05  # boundary layer thickness (m)
NUM_POINTS = 100  # number of wall-normal samples
NOISE_STD = 0.02  # standard deviation of the noise on U0 (m/s)
SEED = 42  # random seed for reproducible noise
CSV_NAME = "boundary_layer_data.csv"


def velocity_profile(y, u_inf=U_INF, delta=DELTA):
    """Square-root profile inside the layer, U_inf outside it."""
    return u_inf * np.sqrt(np.minimum(y / delta, 1.0))


def generate_data(num_points=NUM_POINTS, noise_std=NOISE_STD, seed=SEED):
    """Return Y and the velocity components U0 (noisy), U1 and U2 (zero)."""
    rng = np.random.default_rng(seed)
    y = np.linspace(0, 2 * DELTA, num_points)
    noise = rng.normal(0, noise_std, num_points)
    noise[0] = 0.0  # the fluid sticks to the wall, so u = 0 there without scatter
    u0 = velocity_profile(y) + noise
    u1 = np.zeros(num_points)  # no flow in the y direction
    u2 = np.zeros(num_points)  # no flow in the z direction
    return y, u0, u1, u2


def save_csv(path, y, u0, u1, u2):
    """Write columns U0, U1, U2, X, Y, Z (X = Z = 0) to a CSV file."""
    zeros = np.zeros_like(y)
    data = np.column_stack((u0, u1, u2, zeros, y, zeros))
    np.savetxt(path, data, delimiter=",", header="U0,U1,U2,X,Y,Z", comments="")


def plot_u0(y, u0):
    """Synthetic samples of the streamwise velocity and the curve behind them."""
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.plot(y, u0, "o", ms=4, color=C.orange, label="synthetic samples")
    ax.plot(y, velocity_profile(y), color=C.blue, label="underlying profile", zorder=1)
    ax.axvline(DELTA, color=C.gray, lw=1, ls="--")
    ax.text(DELTA - 0.001, 0.05, r"edge, $y = \delta$", color=C.gray, ha="right")
    ax.set(
        xlabel="wall distance Y [m]",
        ylabel="U0 [m/s]",
        title="Synthetic data: square-root profile plus noise",
    )
    ax.legend(loc="lower right")
    return fig


def plot_all_components(y, u0, u1, u2):
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.plot(y, u0, "o", ms=4, color=C.orange, label="U0, along the wall")
    ax.plot(y, u1, "-", color=C.blue, label="U1, away from the wall")
    ax.plot(y[::4], u2[::4], ".", color=C.aqua, label="U2, sideways")
    ax.set(
        xlabel="wall distance Y [m]",
        ylabel="velocity [m/s]",
        title="Synthetic data: only one component is not zero",
    )
    ax.legend(loc="center right")
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    use_note_style()

    y, u0, u1, u2 = generate_data()

    out_dir = Path(args.output) if args.output else Path.cwd()
    out_dir.mkdir(parents=True, exist_ok=True)
    save_csv(out_dir / CSV_NAME, y, u0, u1, u2)
    print(f"Saved {out_dir / CSV_NAME}")

    figures = {
        "U0_vs_Y": plot_u0(y, u0),
        "U_vs_Y": plot_all_components(y, u0, u1, u2),
    }
    finish_figures(
        {f"{name}.png": fig for (name, fig) in figures.items()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
