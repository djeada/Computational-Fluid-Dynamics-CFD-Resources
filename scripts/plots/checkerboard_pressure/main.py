"""Checkerboard pressure: the null space of collocated linear interpolation.

On a collocated grid, face pressures interpolated linearly from cell centres
give the cell pressure gradient (p_{i+1} - p_{i-1}) / (2 dx). It vanishes for
the checkerboard field p_i = (-1)^i, so momentum never sees that pressure, and
the pressure equation obtained from the divergence of the interpolated
gradient (a stencil of width 2 dx) has the checkerboard in its null space. The
compact Laplacian that Rhie-Chow interpolation produces does not. The first
figure applies the operators to a checkerboard and compares the eigenvalues of
both Laplacians on a periodic grid.

The second figure shows what this does to a flow: creeping flow in a lid-driven
cavity, solved directly for u, v and p on a collocated grid, with linearly
interpolated and with Rhie-Chow face velocities.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

LENGTH = 1.0  # domain length [m]
N_1D = 16  # cells of the 1D periodic grid
N_2D = 12  # cells per side of the 2D periodic grid
N_CAVITY = 16  # cells per side of the lid-driven cavity
ZERO_TOL = 1e-9  # eigenvalues with |lambda| dx^2 below this count as zero


def periodic_shift(n, k):
    """Matrix S with (S p)_i = p_{i+k} on a periodic 1D grid of n cells."""
    return np.roll(np.eye(n), k, axis=1)


def central_gradient(n, dx):
    """Cell gradient from linearly interpolated face pressures.

    p_{i+1/2} = (p_i + p_{i+1}) / 2 gives (p_{i+1/2} - p_{i-1/2}) / dx
    = (p_{i+1} - p_{i-1}) / (2 dx).
    """
    return (periodic_shift(n, 1) - periodic_shift(n, -1)) / (2.0 * dx)


def wide_laplacian(n, dx):
    """Divergence of the interpolated cell gradient: (p_{i+2} - 2 p_i + p_{i-2}) / (4 dx^2)."""
    G = central_gradient(n, dx)
    return G @ G


def compact_laplacian(n, dx):
    """Face-gradient Laplacian (p_{i+1} - 2 p_i + p_{i-1}) / dx^2 (Rhie-Chow type)."""
    return (periodic_shift(n, 1) - 2.0 * np.eye(n) + periodic_shift(n, -1)) / dx**2


def laplacian_2d(laplacian_1d):
    """Kronecker sum L (x) I + I (x) L on an n x n periodic grid."""
    n = laplacian_1d.shape[0]
    identity = np.eye(n)
    return np.kron(laplacian_1d, identity) + np.kron(identity, laplacian_1d)


def checkerboard(n, dims=1):
    """p = (-1)^i in 1D or (-1)^(i + j) in 2D."""
    index = np.indices((n,) * dims).sum(axis=0)
    return (-1.0) ** index


def symbol_wide(theta, dx):
    """Eigenvalue of the wide Laplacian for the Fourier mode exp(i theta j)."""
    return -(np.sin(theta) ** 2) / dx**2


def symbol_compact(theta, dx):
    """Eigenvalue of the compact Laplacian for the Fourier mode exp(i theta j)."""
    return -4.0 * np.sin(theta / 2.0) ** 2 / dx**2


def count_zero_eigenvalues(matrix, dx):
    eigenvalues = np.linalg.eigvalsh(matrix)
    return int(np.sum(np.abs(eigenvalues) * dx**2 < ZERO_TOL)), eigenvalues


def circulant_eigenvalues(matrix):
    """Eigenvalues of a periodic (circulant) operator: the DFT of its first row.

    Entry m belongs to the Fourier mode exp(2 pi i m j / n), wavenumber
    theta_m = 2 pi m / n.
    """
    return np.real(np.fft.fft(matrix[0]))


def solve_cavity(n, rhie_chow=True):
    """Creeping flow in a unit cavity (lid speed 1, viscosity 1), collocated grid.

    Momentum: a_P u_P = sum(a_nb u_nb) + b - h^2 (grad p)_P, with wall pressures
    equal to those of the wall cells. Continuity uses face velocities, either the
    average of the two cells or that average plus the Rhie-Chow term
    -(h^2 / a)_f [(p_N - p_P) / h - average cell gradient]. The equations are
    linear and are solved at once, so no iteration can hide or cause wiggles.
    Returns u, v and p with index [row from the bottom, column]; mean(p) = 0.
    """
    if n < 3:
        raise ValueError("need at least three cells per side")
    h = 1.0 / n
    identity = sp.eye(n)
    diagonal = np.full(n, 2.0)
    diagonal[[0, -1]] = 3.0  # half-cell distance to a wall
    second = sp.diags([-np.ones(n - 1), diagonal, -np.ones(n - 1)], [-1, 0, 1])
    A = (sp.kron(second, identity) + sp.kron(identity, second)).tocsr()
    a_P = A.diagonal()

    # Interior faces of one row of cells: difference and average of two cells.
    ones = np.ones(n - 1)
    difference = sp.diags([-ones, ones], [0, 1], shape=(n - 1, n))
    average = sp.diags([0.5 * ones, 0.5 * ones], [0, 1], shape=(n - 1, n))
    walls = sp.diags(np.r_[-1.0, np.zeros(n - 2), 1.0])
    pressure_sum = -difference.T @ average + walls  # p_e - p_w of each cell

    blocks = {}
    stabilization = sp.csr_matrix((n * n, n * n))
    for axis in ("x", "y"):

        def along(operator, axis=axis):
            if axis == "x":
                return sp.kron(identity, operator)
            return sp.kron(operator, identity)

        force = h * along(pressure_sum)
        to_faces, jump = along(average), along(difference)
        outflow = -h * jump.T
        blocks[axis] = force, outflow @ to_faces
        if rhie_chow:
            compact = sp.diags(to_faces @ (1.0 / a_P)) @ (h * jump)
            wide = to_faces @ sp.diags(1.0 / a_P) @ force
            stabilization = stabilization - outflow @ (compact - wide)

    (G_x, D_x), (G_y, D_y) = blocks["x"], blocks["y"]
    system = sp.bmat([[A, None, G_x], [None, A, G_y], [D_x, D_y, stabilization]])
    system = system.tolil()
    rhs = np.zeros(3 * n * n)
    rhs[n * (n - 1) : n * n] = 2.0  # the lid moves the top row of cells
    # The level of p is free and one continuity equation redundant.
    system[2 * n * n] = 0.0
    system[2 * n * n, 2 * n * n :] = 1.0
    solution = spsolve(system.tocsc(), rhs)
    return tuple(part.reshape(n, n) for part in np.split(solution, 3))


def roughness(p):
    """RMS over a row of the part that alternates, (p_{i-1} - 2 p_i + p_{i+1}) / 4."""
    return float(np.sqrt(np.mean((np.diff(p, 2) / 4.0) ** 2)))


def plot_checkerboard(n=N_1D):
    dx = LENGTH / n
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    operators = (
        (compact_laplacian, symbol_compact, C.blue, "neighbouring cells"),
        (wide_laplacian, symbol_wide, C.red, "interpolated, every second cell"),
    )

    ax = axes[0]
    cells = np.arange(1, n + 1)
    p = checkerboard(n)
    ax.plot(cells, p, "o:", color=C.gray, lw=1.2, label="pressure $p_i$")
    for laplacian, _, color, name in operators:
        ax.plot(cells, laplacian(n, dx) @ p * dx**2, "o-", color=color, label=name)
    ax.set(
        title="The interpolated operator does not see a checkerboard",
        xlabel="cell number",
        ylabel=r"$p$ and $\nabla^2p\,\Delta x^2$ [Pa]",
        ylim=(-5, 7.5),
    )
    ax.legend(loc="upper center", ncols=2)

    ax = axes[1]
    theta = np.linspace(0.0, np.pi, 400)
    modes = 2.0 * np.pi * np.arange(n) / n
    half = modes <= np.pi + 1e-12
    for laplacian, symbol, color, name in operators:
        ax.plot(theta, -symbol(theta, dx) * dx**2, color=color, label=name)
        values = circulant_eigenvalues(laplacian(n, dx))
        ax.plot(modes[half], -values[half] * dx**2, "o", color=color)
    ax.annotate(
        "checkerboard:\nno resistance at all", xy=(np.pi, 0.02), xytext=(2.2, 1.55),
        arrowprops={"arrowstyle": "->", "color": C.gray}, color=C.red,
    )  # fmt: skip
    ax.set(
        title="It has a second zero, at the shortest wave",
        xlabel=r"phase angle per cell $\theta$ [rad]",
        ylabel=r"eigenvalue $-\lambda\,\Delta x^2$",
    )
    ax.set_xticks([0, np.pi / 2, np.pi], ["0", r"$\pi/2$", r"$\pi$"])
    ax.legend(loc="upper left")
    return fig


def plot_cavity(n=N_CAVITY):
    fields = {rc: solve_cavity(n, rc)[2] for rc in (False, True)}
    fig, axes = plt.subplots(
        1, 3, figsize=(15, 4.8), constrained_layout=True, width_ratios=(1, 1, 1.25)
    )
    titles = {False: "Interpolated face velocities", True: "Rhie-Chow face velocities"}
    limit = 5.0
    for ax, (rc, p) in zip(axes, fields.items(), strict=False):
        image = ax.imshow(
            p,
            origin="lower",
            extent=(0, 1, 0, 1),
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
        )
        ax.set(title=titles[rc], xlabel="$x/L$", ylabel="$y/L$")
        ax.grid(False)
    fig.colorbar(image, ax=axes[1], extend="both", label=r"pressure $p\,L/(\mu U)$")

    ax = axes[2]
    x = (np.arange(n) + 0.5) / n
    row = n // 2
    for rc, color, name in (
        (False, C.red, "interpolated"),
        (True, C.blue, "Rhie-Chow"),
    ):
        ax.plot(x, fields[rc][row], "o-", color=color, label=name)
    ax.set(
        title="Pressure just above mid-height",
        xlabel="$x/L$", ylabel=r"pressure $p\,L/(\mu U)$",
    )  # fmt: skip
    ax.legend()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    dx1, dx2 = LENGTH / N_1D, LENGTH / N_2D
    p = checkerboard(N_1D)
    print(f"1D checkerboard, N = {N_1D}:")
    print(
        f"  max |central gradient| = {np.abs(central_gradient(N_1D, dx1) @ p).max():.1e}"
    )
    print(
        f"  max |wide Laplacian|   = {np.abs(wide_laplacian(N_1D, dx1) @ p).max():.1e}"
    )
    print(
        f"  compact Laplacian / p  = {(compact_laplacian(N_1D, dx1) @ p / p)[0] * dx1**2:.1f} / dx^2"
    )
    for name, laplacian in (("wide", wide_laplacian), ("compact", compact_laplacian)):
        zeros_1d, _ = count_zero_eigenvalues(laplacian(N_1D, dx1), dx1)
        zeros_2d, _ = count_zero_eigenvalues(laplacian_2d(laplacian(N_2D, dx2)), dx2)
        print(
            f"  {name:7s} Laplacian: {zeros_1d} zero eigenvalue(s) in 1D (N = {N_1D}), "
            f"{zeros_2d} in 2D ({N_2D} x {N_2D})"
        )
    print("Creeping lid-driven cavity, centre-line velocity and pressure roughness:")
    for n in (N_CAVITY, 2 * N_CAVITY):
        for rhie_chow in (False, True):
            u, _, p = solve_cavity(n, rhie_chow)
            print(
                f"  {n} x {n}, {'Rhie-Chow' if rhie_chow else 'interpolated':12s}: "
                f"min u = {u[:, n // 2].min():.4f}, roughness of p = "
                f"{roughness(p[n // 2]):.4f}"
            )
    finish_figures(
        {
            "checkerboard_pressure.png": plot_checkerboard(),
            "checkerboard_cavity.png": plot_cavity(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
