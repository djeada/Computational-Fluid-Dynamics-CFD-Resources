"""Where a lattice Boltzmann run is accurate, slow or unstable.

Four numerical experiments with the D2Q9 lattice: a lid-driven cavity refined
until it can be compared with a benchmark, decaying vortices run at growing Mach
number, a thin shear layer that makes the BGK collision blow up while a
regularised collision survives, and a chart of the relaxation time that a given
Reynolds number and lattice force on the user.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numba import njit

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

VELOCITIES = np.array(
    [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]
)
WEIGHTS = np.array([4 / 9] + [1 / 9] * 4 + [1 / 36] * 4)
OPPOSITE = np.array([0, 3, 4, 1, 2, 7, 8, 5, 6])

CAVITY_RE = 100.0
CAVITY_SIZES = (16, 24, 32, 48, 64)  # fluid nodes per side
CAVITY_TAU = 0.6  # held fixed, so the lid speed falls as 1/N (diffusive scaling)
# Ghia, Ghia and Shin (1982), Re = 100, u on the vertical centreline: (y, u/U)
GHIA = np.array(
    [
        (0.0547, -0.03717), (0.0625, -0.04192), (0.0703, -0.04775), (0.1016, -0.06434),
        (0.1719, -0.10150), (0.2813, -0.15662), (0.4531, -0.21090), (0.5, -0.20581),
        (0.6172, -0.13641), (0.7344, 0.00332), (0.8516, 0.23151), (0.9531, 0.68717),
        (0.9609, 0.73722), (0.9688, 0.78871), (0.9766, 0.84123),
    ]
)  # fmt: skip

LAYER_SIZE = 128  # nodes per side of the periodic box
LAYER_SPEED = 0.04  # lattice units
LAYER_THINNESS = 80.0  # the layer is about 1/80 of the box thick
LAYER_RE = 3e4  # U N / nu, giving tau = 0.50051

VORTEX_SPEEDS = (0.01, 0.02, 0.04, 0.08, 0.16, 0.32)  # lattice units
VORTEX_SIZES = (32, 64)
VORTEX_TAU = 0.6


def equilibrium(rho, ux, uy):
    """Second-order D2Q9 equilibrium, shape (9, nx, ny)."""
    cu = VELOCITIES[:, 0, None, None] * ux + VELOCITIES[:, 1, None, None] * uy
    square = 1.5 * (ux**2 + uy**2)
    return WEIGHTS[:, None, None] * rho * (1 + 3 * cu + 4.5 * cu**2 - square)


def moments(f):
    """Density and the two velocity components."""
    rho = f.sum(axis=0)
    ux = np.tensordot(VELOCITIES[:, 0], f, axes=1) / rho
    uy = np.tensordot(VELOCITIES[:, 1], f, axes=1) / rho
    return rho, ux, uy


@njit(cache=False)
def _advance(f, tau, steps, lid, walls, regularised, moving_corners, c, w, opposite):
    q, nx, ny = f.shape
    f_new = np.empty_like(f)
    feq = np.empty(q)
    for _ in range(steps):
        for x in range(nx):
            for y in range(ny):
                rho = mx = my = 0.0
                for i in range(q):
                    rho += f[i, x, y]
                    mx += f[i, x, y] * c[i, 0]
                    my += f[i, x, y] * c[i, 1]
                ux, uy = mx / rho, my / rho
                square = 1.5 * (ux * ux + uy * uy)
                pxx = pyy = pxy = 0.0  # non-equilibrium momentum flux
                for i in range(q):
                    cu = c[i, 0] * ux + c[i, 1] * uy
                    feq[i] = w[i] * rho * (1 + 3 * cu + 4.5 * cu * cu - square)
                    departure = f[i, x, y] - feq[i]
                    pxx += c[i, 0] * c[i, 0] * departure
                    pyy += c[i, 1] * c[i, 1] * departure
                    pxy += c[i, 0] * c[i, 1] * departure
                for i in range(q):
                    cx, cy = c[i, 0], c[i, 1]
                    if regularised:  # keep only the part that carries stress
                        departure = 4.5 * w[i] * (
                            (cx * cx - 1 / 3) * pxx
                            + (cy * cy - 1 / 3) * pyy
                            + 2 * cx * cy * pxy
                        )  # fmt: skip
                    else:
                        departure = f[i, x, y] - feq[i]
                    post = feq[i] + (1 - 1 / tau) * departure
                    xt, yt = x + cx, y + cy
                    if walls and (xt < 0 or xt >= nx or yt < 0 or yt >= ny):
                        # The lid moves. Links into a corner end on the fixed side
                        # wall; giving them the lid speed costs an order of accuracy.
                        if yt >= ny and (moving_corners or 0 <= xt < nx):
                            post -= 6 * w[i] * cx * lid
                        f_new[opposite[i], x, y] = post
                    else:
                        f_new[i, xt % nx, yt % ny] = post
        f, f_new = f_new, f
    return f


def advance(
    f, tau, steps, lid=0.0, walls=False, regularised=False, moving_corners=False
):
    """Collide and stream `steps` times; periodic, or a box with half-way walls."""
    flags = (walls, regularised, moving_corners)
    return _advance(f.copy(), tau, steps, lid, *flags, VELOCITIES, WEIGHTS, OPPOSITE)


def cavity(
    n,
    tau=CAVITY_TAU,
    reynolds=CAVITY_RE,
    speed=None,
    tolerance=1e-6,
    moving_corners=False,
):
    """Steady lid-driven cavity; return y/N, u/U on the centreline, and steps.

    The lid speed follows from Re and tau unless it is given, in which case tau does.
    """
    if speed is None:
        speed = reynolds * (tau - 0.5) / 3 / n
    else:
        tau = 0.5 + 3 * speed * n / reynolds
    f = equilibrium(np.ones((n, n)), np.zeros((n, n)), np.zeros((n, n)))
    block = max(100, round(n / speed))  # one lid crossing time
    old, steps = np.zeros((n, n)), 0
    while steps < 200 * block:
        f = advance(f, tau, block, lid=speed, walls=True, moving_corners=moving_corners)
        steps += block
        ux = moments(f)[1]
        if np.abs(ux - old).max() < tolerance * speed:
            break
        old = ux
    centre = ux[n // 2 - 1 : n // 2 + 1].mean(axis=0) / speed
    return (np.arange(n) + 0.5) / n, centre, steps


def minimum(y, u):
    """Vertex of the parabola through the smallest value and its neighbours."""
    k = int(np.argmin(u))
    a, b, c = np.polyfit(y[k - 1 : k + 2] - y[k], u[k - 1 : k + 2], 2)
    return c - b**2 / (4 * a), y[k] - b / (2 * a)


def extrapolate(results):
    """Smallest velocity on an infinitely fine lattice, from the two finest runs."""
    coarse, fine = sorted(results)[-2:]
    a, b = (minimum(*results[n][:2])[0] for n in (coarse, fine))
    return b + (b - a) / ((fine / coarse) ** 2 - 1)


def vortex_error(n, speed, tau=VORTEX_TAU):
    """Relative velocity error of Taylor-Green vortices after half have decayed."""
    k = 2 * np.pi / n
    nu = (tau - 0.5) / 3
    x, y = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    ux, uy = -np.cos(k * x) * np.sin(k * y), np.sin(k * x) * np.cos(k * y)
    rho = 1 - 0.75 * speed**2 * (np.cos(2 * k * x) + np.cos(2 * k * y))
    steps = round(np.log(2) / (2 * nu * k**2))
    f = advance(equilibrium(rho, speed * ux, speed * uy), tau, steps)
    decay = np.exp(-2 * nu * k**2 * steps)
    _, a, b = moments(f)
    error = np.hypot(a / speed - decay * ux, b / speed - decay * uy)
    return np.sqrt(np.mean(error**2) / np.mean(decay**2 * (ux**2 + uy**2)))


def shear_layer(regularised, n=LAYER_SIZE, reynolds=LAYER_RE, samples=40, end=2.0):
    """Two thin shear layers in a periodic box (Minion and Brown, 1997).

    Return times t U/N, kinetic energy / U^2 and {time: vorticity N/U}.
    """
    speed = LAYER_SPEED
    s = (np.arange(n) + 0.5) / n
    x, y = np.meshgrid(s, s, indexing="ij")
    ux = np.where(
        y <= 0.5,
        np.tanh(LAYER_THINNESS * (y - 0.25)),
        np.tanh(LAYER_THINNESS * (0.75 - y)),
    )
    uy = 0.05 * np.sin(2 * np.pi * (x + 0.25))
    f = equilibrium(np.ones((n, n)), speed * ux, speed * uy)
    tau = 0.5 + 3 * speed * n / reynolds
    block = round(end * n / speed / samples)
    times, energy, vorticity = [0.0], [0.5 * np.mean(ux**2 + uy**2)], {}
    for k in range(1, samples + 1):
        f = advance(f, tau, block, regularised=regularised)
        with np.errstate(all="ignore"):
            _, a, b = moments(f)
            now = 0.5 * np.mean(a**2 + b**2) / speed**2
        if not np.isfinite(now) or now > 10:  # it has blown up
            break
        times.append(k * block * speed / n)
        energy.append(now)
        dvdx = np.roll(b, -1, 0) - np.roll(b, 1, 0)
        dudy = np.roll(a, -1, 1) - np.roll(a, 1, 1)
        vorticity[round(times[-1], 3)] = 0.5 * (dvdx - dudy) * n / speed
    return np.array(times), np.array(energy), vorticity


def plot_cavity(results, careless):
    """Centreline velocity against the benchmark, and convergence of its minimum."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    for n, color, marker in ((16, C.orange, "^"), (64, C.blue, "")):
        y, u, _ = results[n]
        left.plot(u, y, marker=marker, ms=6, color=color, label=f"N = {n}", lw=1.6)
    left.plot(GHIA[:, 1], GHIA[:, 0], "o", mfc="white", color=C.ink, ms=6,
              label="Ghia et al. (1982)")  # fmt: skip
    left.set(
        xlabel=r"velocity $u/U$ on the vertical centreline",
        ylabel="height y/N",
        title="Lid-driven cavity at Re = 100",
        ylim=(0, 1),
    )
    left.legend(loc="lower right", fontsize=11)
    sizes = np.array(list(results))
    limit = extrapolate(results)
    for runs, color, marker, label in (
        (careless, C.red, "s", "lid drags the corner links too"),
        (results, C.blue, "o", "corner links belong to the side walls"),
    ):
        lows = np.array([minimum(*runs[n][:2])[0] for n in sizes])
        right.loglog(
            sizes, np.abs(lows - limit), marker + "-", color=color, label=label
        )
    for slope, start in ((1, 0.037), (2, 0.0006)):
        right.loglog(
            sizes, start * (sizes[0] / sizes) ** slope, "--", color=C.gray, lw=1.2
        )
        right.text(sizes[-1] * 1.04, start * (sizes[0] / sizes[-1]) ** slope,
                   f"slope $-{slope}$", va="center", color=C.gray, fontsize=10)  # fmt: skip
    right.set_xticks(sizes, [str(n) for n in sizes])
    right.minorticks_off()
    right.set(
        xlabel="nodes per side N",
        ylabel="error of min u/U",
        title="Two corner links cost an order of accuracy",
        ylim=(2e-5, 0.2),
        xlim=(15, 88),
    )
    right.legend(fontsize=10, loc="upper right")
    fig.tight_layout()
    return fig


def plot_mach(errors):
    """Error of decaying vortices against the lattice velocity."""
    speeds = np.array(VORTEX_SPEEDS)
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    for (n, err), color, marker in zip(errors.items(), (C.orange, C.blue), "so"):
        ax.loglog(speeds, err, marker + "-", color=color, label=f"{n} x {n} nodes")
    fine = np.array([0.02, 0.32])
    ax.loglog(fine, 0.6 * errors[64][-1] * (fine / speeds[-1]) ** 2, "--", color=C.gray,
              lw=1.2, label=r"slope 2 ($Ma^2$)")  # fmt: skip
    ax.axvspan(0.1, 0.36, color="#fdeee6", zorder=0)
    ax.text(0.19, 1.5e-4, "too fast", ha="center", color=C.orange)
    ax.set_xticks(speeds, [f"{s:g}" for s in speeds])
    ax.minorticks_off()
    ax.set(
        xlabel=r"velocity in lattice units $U_{lb}$ (Mach number / 1.73)",
        ylabel="relative velocity error",
        title="A finer lattice cannot repair a Mach number",
        xlim=(0.009, 0.36),
    )
    ax.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_shear_layer(bgk, regularised):
    """The same shear layer with both collisions, and the energy that gives it away."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), layout="constrained")
    last = max(bgk[2])
    for ax, (_, _, fields), name in zip(
        axes, (bgk, regularised), ("BGK", "Regularised")
    ):
        image = ax.imshow(
            fields[last].T, origin="lower", cmap="RdBu_r", vmin=-40, vmax=40,
            extent=(0, 1, 0, 1),
        )  # fmt: skip
        ax.set(title=f"{name}, tU/N = {last:g}", xlabel="x/N", ylabel="y/N")
        ax.grid(False)
    fig.colorbar(image, ax=axes[:2], label="vorticity [U/N]", shrink=0.85)
    axes[2].plot(*regularised[:2], color=C.blue, label="regularised")
    axes[2].plot(*bgk[:2], color=C.red, label="BGK")
    axes[2].plot(bgk[0][-1], bgk[1][-1], "x", color=C.red, ms=11, mew=3)
    axes[2].set(
        xlabel="time tU/N",
        ylabel=r"kinetic energy / $U^2$",
        title="Energy rises before the crash",
        ylim=(0.44, 0.52),
    )
    axes[2].legend(fontsize=11, loc="upper right")
    return fig


def plot_chart(speed=0.1):
    """Relaxation time forced by Reynolds number and lattice size."""
    re = np.logspace(1, 6, 200)
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    for n, color in ((50, C.orange), (200, C.aqua), (800, C.blue)):
        ax.loglog(re, 3 * speed * n / re, color=color, label=f"N = {n}")
    ax.axhspan(1e-5, 0.01, color="#fdeee6", zorder=0)
    ax.axhspan(0.02, 0.5, color="#eef6ff", zorder=0)
    ax.text(13, 1.3e-4, "BGK is likely to blow up\nunless the flow is well resolved",
            color=C.orange, fontsize=11)  # fmt: skip
    ax.text(13, 0.03, "comfortable", color=C.blue, fontsize=11)
    ax.set(
        xlabel=r"Reynolds number $UL/\nu$",
        ylabel=r"$\tau - 1/2$",
        title=rf"High Reynolds number pushes $\tau$ to 1/2 ($U_{{lb}} = {speed}$)",
        ylim=(3e-5, 10),
        xlim=(10, 1e6),
    )
    ax.legend(loc="upper right", fontsize=11, title="nodes per length L")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    results, careless = {}, {}
    for n in CAVITY_SIZES:
        results[n] = cavity(n)
        careless[n] = cavity(n, moving_corners=True)
        low, at = minimum(*results[n][:2])
        speed = CAVITY_RE * (CAVITY_TAU - 0.5) / 3 / n
        print(
            f"cavity N = {n:3d}, U = {speed:.3f}: min u/U = {low:.4f} at y = {at:.4f} "
            f"after {results[n][2]} steps; lid on the corner links: "
            f"{minimum(*careless[n][:2])[0]:.4f}"
        )
    print(f"extrapolated to an infinite lattice: {extrapolate(results):.4f}")
    errors = {n: [vortex_error(n, s) for s in VORTEX_SPEEDS] for n in VORTEX_SIZES}
    for n, err in errors.items():
        print(f"vortices N = {n}: " + ", ".join(f"{e:.2e}" for e in err))
    layers = [shear_layer(kind) for kind in (False, True)]
    for name, (times, energy, _) in zip(("BGK", "regularised"), layers):
        print(f"shear layer, {name}: reached t = {times[-1]:.2f}, E = {energy[-1]:.4f}")
    figures = {
        "lbm_cavity.png": plot_cavity(results, careless),
        "lbm_mach_error.png": plot_mach(errors),
        "lbm_shear_layer.png": plot_shear_layer(*layers),
        "lbm_parameter_chart.png": plot_chart(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
