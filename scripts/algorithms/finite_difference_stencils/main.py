"""Finite-difference weights from the Taylor (Vandermonde) system, their errors and modified wavenumbers.

For an arbitrary set of stencil offsets the weights of a derivative of any
order follow from matching Taylor series, which is a small Vandermonde system.
Fornberg's recursion gives the same weights more stably. The script checks the
order of each stencil on f(x) = exp(sin x), including the round-off floor at
small h, and compares the modified wavenumbers of explicit central, one-sided
and sixth-order compact (Lele 1992) schemes with the exact derivative.

It then puts the stencils to work: a boundary-value problem with accurate and
careless boundary formulas, explicit heat conduction on either side of the
stability limit, and wave packets carried by schemes of different order.
"""

import sys
from fractions import Fraction
from math import factorial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_circulant

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

X0 = 1.0  # evaluation point of the pointwise error study [-]
H_VALUES = np.logspace(0.0, -14.0, 57)  # grid spacings h of the pointwise study [-]
N_COMPACT = 2 ** np.arange(3, 12)  # periodic grid sizes for the compact scheme
MACHINE_EPS = np.finfo(float).eps

# First-derivative stencils (offsets in units of h) shown in the figure.
STENCILS = {
    "forward, 1st order": (0, 1),
    "central, 2nd order": (-1, 0, 1),
    "central, 4th order": (-2, -1, 0, 1, 2),
    "central, 6th order": (-3, -2, -1, 0, 1, 2, 3),
}
ONE_SIDED = {
    "backward, 1st order": (-1, 0),
    "backward, 2nd order": (-2, -1, 0),
    "upwind-biased, 3rd order": (-2, -1, 0, 1),
}

# Sixth-order tridiagonal compact scheme of Lele (1992), eq. (2.1.7):
# alpha f'_{i-1} + f'_i + alpha f'_{i+1}
#     = a (f_{i+1} - f_{i-1}) / (2h) + b (f_{i+2} - f_{i-2}) / (4h)
COMPACT_ALPHA, COMPACT_A, COMPACT_B = 1.0 / 3.0, 14.0 / 9.0, 1.0 / 9.0

PHASE_TOLERANCES = (
    0.01,
    0.001,
)  # relative phase-speed errors for points per wavelength


def fd_weights(offsets, derivative):
    """Weights w with f^(m)(x) ~ h^-m sum_j w_j f(x + s_j h) from the Taylor system.

    Row k of the Vandermonde system is sum_j w_j s_j^k / k! = delta_{km}, for
    k = 0..n-1 with n the number of offsets.
    """
    s = np.asarray(offsets, dtype=float)
    n = s.size
    if derivative >= n:
        raise ValueError("need more offsets than the derivative order")
    k = np.arange(n)
    a = s[None, :] ** k[:, None] / np.array([factorial(int(j)) for j in k])[:, None]
    rhs = np.zeros(n)
    rhs[derivative] = 1.0
    return np.linalg.solve(a, rhs)


def fornberg_weights(z, x, max_derivative):
    """Fornberg's (1988) recursion: weights for derivatives 0..m at z on nodes x.

    Returns an array c of shape (len(x), m + 1); column m holds the weights of
    the m-th derivative for physical (not scaled) node positions.
    """
    x = np.asarray(x, dtype=float)
    n = x.size
    c = np.zeros((n, max_derivative + 1))
    c1 = 1.0
    c4 = x[0] - z
    c[0, 0] = 1.0
    for i in range(1, n):
        mn = min(i, max_derivative)
        c2 = 1.0
        c5 = c4
        c4 = x[i] - z
        for j in range(i):
            c3 = x[i] - x[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c


def truncation_error(offsets, weights, derivative, max_terms=12):
    """Order p and leading coefficient C of the error C h^p f^(m+p).

    The moments sum_j w_j s_j^q / q! vanish for q < n except q = m; the first
    non-zero moment beyond m gives the leading error term.
    """
    s = np.asarray(offsets, dtype=float)
    for q in range(derivative + 1, derivative + 1 + max_terms):
        moment = np.sum(weights * s**q) / factorial(q)
        if abs(moment) > 1e-10:
            return q - derivative, moment
    raise ValueError("no non-zero error term found")


def as_fraction(value, max_denominator=10000):
    """Rational form of a weight for printing."""
    return Fraction(value).limit_denominator(max_denominator)


def apply_stencil(f, x0, h, offsets, derivative=1):
    """Pointwise finite-difference derivative of a callable f at x0."""
    w = fd_weights(offsets, derivative)
    values = np.array([f(x0 + s * h) for s in offsets])
    return np.dot(w, values) / h**derivative


def periodic_derivative(u, h, offsets):
    """First derivative of periodic samples u with an explicit stencil."""
    w = fd_weights(offsets, 1)
    return sum(wj * np.roll(u, -s) for wj, s in zip(w, offsets)) / h


def compact_derivative(u, h, alpha=COMPACT_ALPHA, a=COMPACT_A, b=COMPACT_B):
    """Sixth-order compact first derivative on a periodic grid.

    Builds the right-hand side from the explicit part and solves the cyclic
    tridiagonal system with a circulant solver.
    """
    n = u.size
    rhs = a * (np.roll(u, -1) - np.roll(u, 1)) / (2 * h) + b * (
        np.roll(u, -2) - np.roll(u, 2)
    ) / (4 * h)
    column = np.zeros(n)
    column[0] = 1.0
    column[1] = alpha
    column[-1] = alpha
    return solve_circulant(column, rhs)


def modified_wavenumber(offsets, theta):
    """k_eff h of an explicit first-derivative stencil for theta = k h.

    Applying the stencil to exp(i k x) gives i k_eff exp(i k x), so
    k_eff h = -i sum_j w_j exp(i s_j theta).
    """
    w = fd_weights(offsets, 1)
    phase = np.exp(1j * np.outer(theta, offsets))
    return -1j * phase @ w


def compact_modified_wavenumber(theta, alpha=COMPACT_ALPHA, a=COMPACT_A, b=COMPACT_B):
    """k_eff h of the tridiagonal compact scheme (real: the scheme is central)."""
    return (a * np.sin(theta) + 0.5 * b * np.sin(2 * theta)) / (
        1.0 + 2.0 * alpha * np.cos(theta)
    )


def points_per_wavelength(keff_function, tolerance, n_theta=200001):
    """Smallest points per wavelength 2 pi / theta with |Re k_eff / k - 1| < tolerance."""
    theta = np.linspace(1e-6, np.pi, n_theta)
    error = np.abs(np.real(keff_function(theta)) / theta - 1.0)
    bad = np.nonzero(error > tolerance)[0]
    theta_max = theta[bad[0] - 1] if bad.size else np.pi
    return 2 * np.pi / theta_max


def test_function(x):
    return np.exp(np.sin(x))


def test_derivative(x):
    return np.cos(x) * np.exp(np.sin(x))


def pointwise_errors(h_values=H_VALUES, x0=X0):
    """Absolute error of each stencil at x0 for every h."""
    exact = test_derivative(x0)
    return {
        name: np.array(
            [
                abs(apply_stencil(test_function, x0, h, offsets) - exact)
                for h in h_values
            ]
        )
        for name, offsets in STENCILS.items()
    }


def compact_errors(n_values=N_COMPACT):
    """Maximum error of the compact scheme on periodic grids of n points."""
    h = 2 * np.pi / n_values
    errors = []
    for n in n_values:
        x = 2 * np.pi * np.arange(n) / n
        du = compact_derivative(test_function(x), 2 * np.pi / n)
        errors.append(np.max(np.abs(du - test_derivative(x))))
    return h, np.array(errors)


def observed_orders(h, err):
    """Local slopes log(e_k / e_k+1) / log(h_k / h_k+1)."""
    return np.log(err[:-1] / err[1:]) / np.log(h[:-1] / h[1:])


def solve_poisson(n, right="full"):
    """Solve -phi'' = pi^2 sin(pi x), phi(0) = phi(1) = 0, with spacing h = 1/n.

    The exact solution is sin(pi x). "full" uses all n intervals. Because the
    solution is symmetric it is enough to compute the left half with the slope
    condition phi'(1/2) = 0 (n must be even), imposed with a "ghost" node
    (second order) or with a "two-point" difference (first order).
    """
    h = 1.0 / n
    m = n if right == "full" else n // 2
    x = h * np.arange(m + 1)
    a = (np.diag(np.full(m + 1, 2.0)) - np.eye(m + 1, k=1) - np.eye(m + 1, k=-1)) / h**2
    b = np.pi**2 * np.sin(np.pi * x)
    a[0], b[0] = 0.0, 0.0
    a[0, 0] = 1.0
    if right == "full":
        a[m], b[m] = 0.0, 0.0
        a[m, m] = 1.0
    elif right == "ghost":
        a[m, m - 1] = -2.0 / h**2  # phi_{m+1} = phi_{m-1} by symmetry
    elif right == "two-point":
        a[m], b[m] = 0.0, 0.0
        a[m, m - 1 : m + 1] = -1.0, 1.0
    else:
        raise ValueError(f"unknown boundary treatment: {right}")
    return x, np.linalg.solve(a, b)


def poisson_error(n, right="full"):
    """Largest nodal error of solve_poisson."""
    x, phi = solve_poisson(n, right)
    return np.max(np.abs(phi - np.sin(np.pi * x)))


def heat_ftcs(phi, r, steps):
    """Explicit steps phi_i += r (phi_{i+1} - 2 phi_i + phi_{i-1}), ends held fixed."""
    phi = np.array(phi, dtype=float)
    for _ in range(steps):
        phi[1:-1] += r * (phi[2:] - 2.0 * phi[1:-1] + phi[:-2])
    return phi


def advect(u, distance, keff_function):
    """Carry periodic samples u over `distance` cells with a semi-discrete scheme.

    Time is integrated exactly, mode by mode, so that the only error is the one
    made by the difference formula: exp(-i k_eff dx * distance).
    """
    theta = 2.0 * np.pi * np.fft.rfftfreq(u.size)
    symbol = np.asarray(keff_function(theta), dtype=complex)
    if u.size % 2 == 0:
        symbol[-1] = 1j * symbol[-1].imag  # the sawtooth can decay but not move
    return np.fft.irfft(np.fft.rfft(u) * np.exp(-1j * symbol * distance), u.size)


def wave_packet(x, centre, wavelength, width):
    """Gaussian-modulated cosine; all lengths in cells."""
    s = np.asarray(x) - centre
    return np.exp(-((s / width) ** 2)) * np.cos(2.0 * np.pi * s / wavelength)


def explicit(offsets):
    """Modified wavenumber of an explicit stencil as a function of theta."""
    return lambda theta: modified_wavenumber(offsets, theta)


def plot_secants(h=0.5):
    """The three difference quotients of sin x at x = 1 as slopes of chords."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    x = np.linspace(0.3, 1.9, 200)
    f0, slope = np.sin(X0), np.cos(X0)
    ax.plot(x, np.sin(x), color=C.ink, label=r"$\phi = \sin x$")
    t = np.array([0.35, 1.6])
    ax.plot(t, f0 + slope * (t - X0), color=C.blue, label=f"tangent, slope {slope:.3f}")
    chords = (
        ("backward", X0 - h, X0, C.aqua),
        ("forward", X0, X0 + h, C.orange),
        ("central", X0 - h, X0 + h, C.violet),
    )
    for name, left, right, color in chords:
        ends = np.array([left, right])
        chord = np.diff(np.sin(ends))[0] / (right - left)
        label = f"{name} chord, slope {chord:.3f}"
        ax.plot(ends, np.sin(ends), "--", color=color, label=label)
    nodes = np.array([X0 - h, X0, X0 + h])
    ax.plot(nodes, np.sin(nodes), "o", color=C.ink, ms=8, zorder=5)
    names = (r"$x - h$", "$x$", r"$x + h$")
    for node, name, dy in zip(nodes, names, (-0.05, -0.06, 0.03)):
        ax.text(node + 0.02, np.sin(node) + dy, name, size=13)
    ax.set(
        xlabel="x [-]",
        ylabel=r"$\phi$ [-]",
        title="The central chord is almost parallel to the tangent",
    )
    ax.legend(loc="lower right", fontsize=11)
    return fig


def plot_round_off(errors):
    """Truncation error on the right, round-off on the left."""
    fig, ax = plt.subplots(figsize=(8, 5))
    shown = ("forward, 1st order", "central, 2nd order", "central, 4th order")
    for name, color in zip(shown, (C.orange, C.blue, C.aqua)):
        ax.loglog(H_VALUES, errors[name], "o-", color=color, ms=4, lw=1.5, label=name)
        k = np.argmin(errors[name])
        ax.plot(H_VALUES[k], errors[name][k], "o", ms=12, mfc="none", color=C.red)
    model = MACHINE_EPS * test_function(X0) / H_VALUES
    label = r"round-off, $\epsilon_{\mathrm{mach}}|f|/h$"
    ax.loglog(H_VALUES, model, ":", color=C.gray, label=label)
    ax.set(
        xlabel="grid spacing h [-]",
        ylabel="error in $f'(1)$ [-]",
        title="Past the circles, a smaller h makes things worse",
        ylim=(1e-15, 1e1),
    )
    ax.legend(loc="lower left", fontsize=11)
    return fig


def plot_boundary_value():
    """Poisson problem: four intervals, and the price of a careless boundary."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    fine = np.linspace(0, 1, 200)
    left.plot(fine, np.sin(np.pi * fine), color=C.blue, label=r"exact, $\sin\pi x$")
    left.plot(*solve_poisson(4), "o-", color=C.orange, label="five nodes")
    label = "half domain, two-point slope"
    left.plot(*solve_poisson(4, "two-point"), "^-", color=C.red, label=label)
    n = 2 ** np.arange(2, 9)
    cases = (
        ("ghost", C.orange, "o-", "ghost node (same as full domain)"),
        ("two-point", C.red, "^-", "two-point slope"),
    )
    for treatment, color, marker, label in cases:
        error = [poisson_error(k, treatment) for k in n]
        right.loglog(1.0 / n, error, marker, color=color, label=label)
    left.set(xlabel="x [-]", ylabel=r"$\phi$ [-]", title="Spacing h = 1/4")
    left.set_ylim(0, 1.75)
    left.legend(loc="upper left", fontsize=11)
    right.set(
        xlabel="grid spacing h [-]",
        ylabel="largest error [-]",
        title="One careless formula lowers the order",
    )
    right.legend(loc="lower right", fontsize=11)
    fig.tight_layout()
    return fig


def plot_heat_limit():
    """The same rod just below and just above the explicit stability limit."""
    alpha, length, n = 1.2e-5, 0.1, 20  # steel [m^2/s], rod length [m], intervals
    h = length / n
    x = np.linspace(0, length, n + 1)
    start = np.where(np.abs(x - length / 2) < 0.021, 100.0, 20.0)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    cases = ((0.45, C.blue, "smooth"), (0.55, C.red, "a growing sawtooth"))
    for ax, (r, color, verdict) in zip(axes, cases):
        dt = r * h**2 / alpha
        steps = round(12.0 / dt)
        ax.plot(1e3 * x, start, color=C.gray, lw=1.5, ls="--", label="start")
        label = f"after {steps} steps ({steps * dt:.0f} s)"
        ax.plot(1e3 * x, heat_ftcs(start, r, steps), "o-", color=color, label=label)
        ax.set(
            xlabel="position along the rod [mm]",
            title=f"dt = {dt:.2f} s, r = {r}: {verdict}",
        )
        ax.legend(loc="upper left", fontsize=11)
        ax.set_ylim(-20, 165)
    axes[0].set_ylabel("temperature [°C]")
    fig.tight_layout()
    return fig


def plot_modified_wavenumbers():
    """Dispersion of central schemes; dispersion and damping of one-sided ones."""
    theta = np.linspace(0.0, np.pi, 400)
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5))
    left.plot(theta, theta, color=C.ink, lw=1.5, label="exact")
    central = [
        (name, modified_wavenumber(offsets, theta).real)
        for name, offsets in STENCILS.items()
        if name.startswith("central")
    ]
    central.append(("compact, 6th order", compact_modified_wavenumber(theta)))
    for (name, curve), color in zip(central, (C.orange, C.aqua, C.violet, C.blue)):
        left.plot(theta, curve, color=color, label=name)
    left.set(
        ylabel=r"Re $k_{\mathrm{eff}}\,\Delta x$ [-]",
        title="Short waves are carried too slowly",
        ylim=(0, np.pi),
    )
    for (name, offsets), color in zip(ONE_SIDED.items(), (C.orange, C.aqua, C.violet)):
        curve = modified_wavenumber(offsets, theta).imag
        right.plot(theta, curve, color=color, label=name)
    right.plot(theta, 0 * theta, color=C.ink, lw=1.5, label="exact, and all central")
    right.set(
        ylabel=r"Im $k_{\mathrm{eff}}\,\Delta x$ [-]",
        title="Upwind formulas also damp them",
    )
    for ax in (left, right):
        ax.set_xlabel(r"wavenumber $k\Delta x$ [rad]")
        ax.set_xticks(
            np.pi * np.arange(5) / 4,
            ["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"],
        )
    left.legend(loc="upper left", fontsize=11)
    right.legend(loc="lower left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_wave_packets():
    """A resolved and a poorly resolved packet after the same journey."""
    n, start, distance = 512, 120, 160
    x = np.arange(n)
    schemes = (
        ("2nd order", explicit((-1, 0, 1)), C.orange),
        ("4th order", explicit((-2, -1, 0, 1, 2)), C.aqua),
        ("compact, 6th order", compact_modified_wavenumber, C.blue),
    )
    fig, axes = plt.subplots(3, 2, figsize=(12, 7), sharex="col", sharey=True)
    for column, (wavelength, width) in enumerate(((8, 14), (3, 14))):
        u = wave_packet(x, start, wavelength, width)
        envelope = np.exp(-(((x - start - distance) / width) ** 2))
        for ax, (name, keff, color) in zip(axes[:, column], schemes):
            place = (0.2, 0.5)[column]
            ax.fill_between(x, -envelope, envelope, color=C.light, lw=0)
            ax.plot(x, advect(u, distance, keff), color=color, lw=1.5)
            ax.axvline(start, color=C.gray, lw=1, ls=":")
            ax.text(place, 0.8, name, color=color, transform=ax.transAxes)
        axes[0, column].set_title(f"{wavelength} points per wavelength")
        axes[-1, column].set_xlabel("position [cells]")
    axes[0, 0].set_xlim(80, 340)
    axes[0, 1].set_xlim(0, 340)
    for ax in axes[:, 0]:
        ax.set_ylabel("u [-]")
    fig.tight_layout()
    return fig


def report():
    print("First-derivative weights (offsets in units of h):")
    for name, offsets in {**STENCILS, **ONE_SIDED}.items():
        w = fd_weights(offsets, 1)
        p, c = truncation_error(offsets, w, 1)
        weights = ", ".join(str(as_fraction(v)) for v in w)
        print(
            f"  {name:26s} offsets {offsets}: [{weights}], "
            f"error {as_fraction(c)} h^{p} f^({p + 1})"
        )
    for offsets in ((-1, 0, 1), (-2, -1, 0, 1, 2), (0, 1, 2, 3)):
        w = fd_weights(offsets, 2)
        p, c = truncation_error(offsets, w, 2)
        weights = ", ".join(str(as_fraction(v)) for v in w)
        print(
            f"  2nd derivative, offsets {offsets}: [{weights}], "
            f"error {as_fraction(c)} h^{p} f^({p + 2})"
        )

    errors = pointwise_errors()
    print("Smallest pointwise error and the h where it occurs:")
    for name, err in errors.items():
        k = np.argmin(err)
        print(f"  {name:22s} min error {err[k]:.2e} at h = {H_VALUES[k]:.1e}")
    h_c, e_c = compact_errors()
    print("Compact scheme, max error on periodic grids:")
    for n, e in zip(N_COMPACT, e_c):
        print(f"  N = {n:5d}: {e:.3e}")
    print("  observed orders:", " ".join(f"{p:.2f}" for p in observed_orders(h_c, e_c)))

    print("Largest error of the Poisson problem for N = 4, 8, 16, 32 intervals:")
    for right in ("full", "ghost", "two-point"):
        values = ", ".join(f"{poisson_error(n, right):.2e}" for n in (4, 8, 16, 32))
        print(f"  {right:10s} {values}")

    print("Points per wavelength for a relative phase-speed error below tolerance:")
    schemes = {
        name: (lambda t, o=offsets: modified_wavenumber(o, t))
        for name, offsets in STENCILS.items()
        if not name.startswith("forward")
    }
    schemes["compact, 6th order"] = compact_modified_wavenumber
    for name, fn in schemes.items():
        ppw = [points_per_wavelength(fn, tol) for tol in PHASE_TOLERANCES]
        print(f"  {name:22s} 1%: {ppw[0]:5.1f}   0.1%: {ppw[1]:5.1f}")
    return errors, (h_c, e_c)


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    errors, _ = report()
    figures = {
        "finite_difference_stencils.png": plot_modified_wavenumbers(),
        "finite_difference_secants.png": plot_secants(),
        "finite_difference_round_off.png": plot_round_off(errors),
        "finite_difference_boundary_value.png": plot_boundary_value(),
        "finite_difference_heat_limit.png": plot_heat_limit(),
        "finite_difference_wave_packets.png": plot_wave_packets(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
