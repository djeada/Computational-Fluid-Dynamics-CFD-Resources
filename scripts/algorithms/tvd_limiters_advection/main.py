"""TVD flux limiters on periodic 1D linear advection of a Gaussian, square wave and triangle.

Advects a profile made of a smooth Gaussian, a square wave and a triangle
once around a periodic domain with the explicit flux-limited scheme of Sweby
(1984). The limiter psi(r) selects the method: psi = 0 is first-order upwind,
psi = 1 is Lax-Wendroff, and the minmod, van Leer, superbee, MC and van Albada
limiters give second-order TVD schemes (for linear advection this is the same
update as MUSCL-Hancock with the corresponding slope limiter). The script
checks that the total variation never grows for the TVD schemes, that the
integral of phi is conserved to round-off, and measures the order of accuracy
on a smooth sine wave. It draws the transported profiles, the total variation
history, the Sweby diagram with the TVD region shaded and the error against
the number of cells.

A steady 2D test carries a step at 45 degrees across a square grid, to show the
false diffusion of upwinding and how a limiter removes most of it.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

VELOCITY = 1.0  # advection speed u (m/s)
LENGTH = 1.0  # periodic domain length (m)
N_CELLS = 200  # cells for the profile test
COURANT = 0.5  # C = u dt / dx [-]
PERIODS = 1  # number of times the profile crosses the domain
N_CONVERGENCE = (25, 50, 100, 200, 400, 800)  # cells for the sine-wave study
SUBSAMPLES = 32  # quadrature points per cell for the initial cell averages
RATIO_LIMIT = 1e6  # every limiter is constant to six digits beyond this r


def psi_upwind(r):
    return np.zeros_like(r)


def psi_lax_wendroff(r):
    return np.ones_like(r)


def psi_minmod(r):
    return np.maximum(0.0, np.minimum(1.0, r))


def psi_van_leer(r):
    return (r + np.abs(r)) / (1.0 + np.abs(r))


def psi_superbee(r):
    return np.maximum.reduce(
        [np.zeros_like(r), np.minimum(2.0 * r, 1.0), np.minimum(r, 2.0)]
    )


def psi_mc(r):
    return np.maximum(0.0, np.minimum.reduce([2.0 * r, 0.5 * (1.0 + r), 2.0 + 0 * r]))


def psi_van_albada(r):
    return np.where(r > 0.0, (r * r + r) / (r * r + 1.0), 0.0)


LIMITERS = {
    "upwind": psi_upwind,
    "Lax-Wendroff": psi_lax_wendroff,
    "minmod": psi_minmod,
    "van Leer": psi_van_leer,
    "superbee": psi_superbee,
    "MC": psi_mc,
    "van Albada": psi_van_albada,
}
TVD_LIMITERS = ("minmod", "van Leer", "superbee", "MC", "van Albada")
PLOTTED = ("upwind", "Lax-Wendroff", "minmod", "van Leer", "superbee")
COLORS = {
    "upwind": C.orange,
    "Lax-Wendroff": C.red,
    "minmod": C.gray,
    "van Leer": C.blue,
    "superbee": C.violet,
    "MC": C.aqua,
    "van Albada": C.yellow,
}


def profile(x):
    """Gaussian at x = 0.15, square wave on [0.35, 0.55], triangle on [0.7, 0.9]."""
    gauss = np.exp(-(((x - 0.15) / 0.05) ** 2))
    square = ((x >= 0.35) & (x <= 0.55)).astype(float)
    triangle = np.maximum(0.0, 1.0 - np.abs(x - 0.8) / 0.1)
    return gauss + square + triangle


def smooth_profile(x):
    return np.sin(2.0 * np.pi * x / LENGTH)


def cell_averages(func, n):
    """Cell averages of func on n uniform cells by midpoint sub-sampling."""
    dx = LENGTH / n
    offsets = (np.arange(SUBSAMPLES) + 0.5) / SUBSAMPLES * dx
    x_left = np.arange(n) * dx
    return func(x_left[:, None] + offsets[None, :]).mean(axis=1)


def smoothness_ratio(phi):
    """r_i = (phi_i - phi_(i-1)) / (phi_(i+1) - phi_i) on a periodic grid.

    Where the denominator vanishes r is set to 0. The limited correction is
    psi(r) times that denominator, so the choice does not matter. Very large
    ratios are clipped so that limiters with r^2 cannot overflow.
    """
    num = phi - np.roll(phi, 1)
    den = np.roll(phi, -1) - phi
    safe = np.abs(den) > 1e-300
    ratio = np.zeros_like(den)
    with np.errstate(over="ignore"):
        np.divide(num, den, out=ratio, where=safe)
    return np.clip(ratio, -RATIO_LIMIT, RATIO_LIMIT), den


def step(phi, psi, courant, velocity=VELOCITY):
    """One step of the flux-limited scheme for u > 0, in conservative form.

    F_(i+1/2) = u phi_i + u (1 - C)/2 psi(r_i)(phi_(i+1) - phi_i), and
    phi_i^(n+1) = phi_i - (C / u)(F_(i+1/2) - F_(i-1/2)).
    """
    r, den = smoothness_ratio(phi)
    flux = velocity * (phi + 0.5 * (1.0 - courant) * psi(r) * den)
    return phi - (courant / velocity) * (flux - np.roll(flux, 1))


def total_variation(phi):
    return np.sum(np.abs(np.roll(phi, -1) - phi))


def advect(phi0, psi, n_steps, courant=COURANT):
    """Advance n_steps; return the final field and TV and integral histories."""
    phi = phi0.copy()
    tv = np.empty(n_steps + 1)
    mass = np.empty(n_steps + 1)
    tv[0], mass[0] = total_variation(phi), phi.sum()
    for k in range(1, n_steps + 1):
        phi = step(phi, psi, courant)
        tv[k], mass[k] = total_variation(phi), phi.sum()
    return phi, tv, mass


def steps_per_period(n, courant=COURANT):
    steps = round(n / courant)
    if not np.isclose(steps * courant, n):
        raise ValueError("choose C so that one period is a whole number of steps")
    return steps


def profile_test(n=N_CELLS, periods=PERIODS, courant=COURANT):
    """Transport the composite profile with every limiter."""
    phi0 = cell_averages(profile, n)
    n_steps = periods * steps_per_period(n, courant)
    results = {}
    for name, psi in LIMITERS.items():
        phi, tv, mass = advect(phi0, psi, n_steps, courant)
        results[name] = {
            "phi": phi,
            "tv": tv,
            "l1": np.mean(np.abs(phi - phi0)),
            "max": phi.max(),
            "min": phi.min(),
            "max_tv_increase": np.max(np.diff(tv)),
            "mass_drift": np.max(np.abs(mass - mass[0])) / n,
        }
    return phi0, n_steps, results


def convergence_test(n_values=N_CONVERGENCE, courant=COURANT):
    """L1 error after one period of a sine wave for every limiter."""
    n_values = np.array(n_values)
    errors = {name: [] for name in LIMITERS}
    for n in n_values:
        phi0 = cell_averages(smooth_profile, n)
        n_steps = steps_per_period(n, courant)
        for name, psi in LIMITERS.items():
            phi, _, _ = advect(phi0, psi, n_steps, courant)
            errors[name].append(np.mean(np.abs(phi - phi0)))
    return n_values, {k: np.array(v) for k, v in errors.items()}


def observed_order(n_values, errors):
    return np.log(errors[-2] / errors[-1]) / np.log(n_values[-1] / n_values[-2])


def diagonal_flow(n, psi=psi_upwind, tol=1e-5, max_iter=1000):
    """Steady convection of a step at 45 degrees to an n x n grid, no diffusion.

    phi = 1 enters through the left side and phi = 0 through the bottom, with
    u = v, so the exact solution is 1 above the diagonal and 0 below. The upwind
    part is implicit and gives phi_P = (phi_W + phi_S) / 2; the limited
    correction psi(r)(phi_D - phi_U)/2 is added by deferred correction.
    Returns phi[i, j] (i along x) and the number of corrections.
    """
    index = np.arange(n * n).reshape(n, n)
    ones = np.ones(n * n - n)
    west = sp.csr_matrix((ones, (index[1:].ravel(), index[:-1].ravel())), (n * n,) * 2)
    south = sp.csr_matrix(
        (ones, (index[:, 1:].ravel(), index[:, :-1].ravel())), (n * n,) * 2
    )
    lu = splu(sp.csc_matrix(2.0 * sp.identity(n * n) - west - south))
    inflow = np.zeros((n, n))
    inflow[0] = 1.0

    def face_corrections(phi, value):
        """Corrections on the n + 1 faces along axis 0, with inflow `value`."""
        ghost = np.full((2, n), value)
        ext = np.concatenate((ghost, phi, phi[-1:]))
        den = ext[2:] - ext[1:-1]
        num = ext[1:-1] - ext[:-2]
        safe = np.abs(den) > 1e-12
        ratio = np.divide(num, den, out=np.zeros_like(den), where=safe)
        return 0.5 * psi(np.clip(ratio, -RATIO_LIMIT, RATIO_LIMIT)) * den

    phi = lu.solve(inflow.ravel()).reshape(n, n)
    if psi is psi_upwind:
        return phi, 0
    for iteration in range(1, max_iter + 1):
        x_faces = face_corrections(phi, 1.0)
        y_faces = face_corrections(phi.T, 0.0).T
        rhs = inflow - np.diff(x_faces, axis=0) - np.diff(y_faces, axis=1)
        new = lu.solve(rhs.ravel()).reshape(n, n)
        change = np.abs(new - phi).max()
        phi = new
        if change < tol:
            return phi, iteration
    raise RuntimeError("deferred correction did not converge")


def make_profile_figure(phi0, n_steps, results, n=N_CELLS):
    x = (np.arange(n) + 0.5) * LENGTH / n
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.6))
    for ax, name in zip(axes.flat, PLOTTED):
        ax.plot(x, phi0, color=C.ink, lw=1.2, label="exact")
        ax.plot(x, results[name]["phi"], "o", color=COLORS[name], ms=3, label=name)
        ax.set(title=f"{name}: error {results[name]['l1']:.3f}", ylim=(-0.3, 1.6))
        ax.set(xlabel="x [m]", ylabel=r"$\phi$ [-]")
        ax.legend(loc="upper center", ncol=2, fontsize=10)

    ax = axes[1, 2]
    t = np.arange(n_steps + 1) * COURANT * (LENGTH / n) / VELOCITY
    for name in PLOTTED:
        if name != "minmod":
            tv = results[name]["tv"]
            ax.plot(t, tv / tv[0], color=COLORS[name], label=name)
    ax.set(
        xlabel="time [s]",
        ylabel=r"$TV/TV_0$ [-]",
        title="Total variation",
        ylim=(0.6, 1.65),
    )
    ax.legend(loc="upper center", ncol=2, fontsize=10)
    fig.tight_layout()
    return fig


def make_sweby_figure(conv):
    n_values, errors = conv
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
    ax = axes[0]
    r = np.linspace(0.0, 3.0, 601)
    ax.fill_between(r, 0.0, np.minimum(2 * r, 2.0), color="#ececec")
    lower = np.minimum(r, 1.0)
    upper = np.maximum(np.minimum(2 * r, 1.0), np.minimum(r, 2.0))
    ax.fill_between(r, lower, upper, color="#cfe4fb")
    for name in ("minmod", "van Leer", "superbee"):
        ax.plot(r, LIMITERS[name](r), color=COLORS[name], lw=2.5, label=name)
    ax.plot(r, 1 + 0 * r, "--", color=C.red, lw=1.5, label="Lax-Wendroff")
    ax.plot([1.0], [1.0], "o", color=C.ink, ms=7, zorder=5)
    ax.text(2.2, 0.35, "bounded", color=C.gray)
    ax.text(2.1, 1.68, "bounded and\nsecond order", color=C.gray)
    ax.set(
        xlim=(0, 3),
        ylim=(0, 2.9),
        xlabel="ratio of gradients r [-]",
        ylabel=r"limiter $\psi(r)$ [-]",
        title="Where a limiter may run",
    )
    ax.legend(loc="upper left", ncol=2, fontsize=11)

    ax = axes[1]
    for name in ("upwind", "minmod", "Lax-Wendroff", "van Leer"):
        p = observed_order(n_values, errors[name])
        label = f"{name} (order {p:.2f})"
        ax.loglog(n_values, errors[name], "o-", color=COLORS[name], label=label)
    ax.set_xticks(n_values, [str(n) for n in n_values])
    ax.minorticks_off()
    ax.set(
        xlabel="number of cells [-]",
        ylabel="mean error [-]",
        title="A smooth wave: second order kept",
    )
    ax.legend(loc="lower left", fontsize=11)
    fig.tight_layout()
    return fig


def make_diagonal_figure(n=40):
    """A step carried at 45 degrees: upwind, limited, and a cut across the flow."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    x = (np.arange(n) + 0.5) / n
    cut = (x - (1 - x)) / np.sqrt(2)  # distance from the diagonal
    for ax, name in zip(axes, ("upwind", "van Leer")):
        phi, _ = diagonal_flow(n, LIMITERS[name])
        ax.imshow(
            phi.T, origin="lower", extent=(0, 1, 0, 1), cmap=BLUES, vmin=0, vmax=1
        )
        ax.plot([0, 1], [0, 1], "--", color=C.orange, lw=1.5)
        ax.plot([0, 1], [1, 0], ":", color=C.ink, lw=1.5)
        ax.set(title=name, xlabel="x [m]", ylabel="y [m]")
        ax.grid(False)
        across = phi[np.arange(n), n - 1 - np.arange(n)]
        axes[2].plot(cut, across, "o-", ms=4, color=COLORS[name], label=name)
    axes[2].plot([-0.7, 0, 0, 0.7], [1, 1, 0, 0], color=C.ink, lw=1.2, label="exact")
    axes[2].set(
        xlabel="distance from the diagonal [m]",
        ylabel=r"$\phi$ [-]",
        title="Cut along the dotted line",
    )
    axes[2].legend(loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    phi0, n_steps, results = profile_test()
    print(
        f"Composite profile, N = {N_CELLS}, C = {COURANT}, {n_steps} steps "
        f"({PERIODS} period), TV(phi0) = {total_variation(phi0):.4f}"
    )
    print(
        "  scheme         L1 error   max phi   min phi   TV end/TV0  max dTV/step  mass drift"
    )
    for name, res in results.items():
        print(
            f"  {name:13s} {res['l1']:9.5f} {res['max']:9.4f} {res['min']:9.4f}"
            f" {res['tv'][-1] / res['tv'][0]:10.4f} {res['max_tv_increase']:12.2e}"
            f" {res['mass_drift']:11.1e}"
        )
    conv = convergence_test()
    print("Sine wave, L1 error after one period")
    n_values, errors = conv
    print("  N            " + " ".join(f"{n:9d}" for n in n_values))
    for name, err in errors.items():
        print(
            f"  {name:13s}"
            + " ".join(f"{e:9.2e}" for e in err)
            + f"   p = {observed_order(n_values, err):.2f}"
        )

    finish_figures(
        {
            "tvd_advection_profiles.png": make_profile_figure(phi0, n_steps, results),
            "sweby_diagram.png": make_sweby_figure(conv),
            "tvd_diagonal_flow.png": make_diagonal_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
