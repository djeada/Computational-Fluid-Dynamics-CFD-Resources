"""Fourier and Chebyshev spectral differentiation compared with 2nd- and 4th-order finite differences.

On a smooth periodic function the FFT derivative converges exponentially in
the number of points N, while finite differences converge as N^-2 and N^-4.
Chebyshev collocation recovers exponential convergence for a smooth
non-periodic function. For |sin x|, whose derivative jumps, every method
converges at the same slow algebraic rate and the spectral derivative shows
Gibbs oscillations. The script also checks the 3/2 rule for de-aliasing a
quadratic product, and solves Burgers' equation on a coarse grid with and
without de-aliasing: without it the energy grows until the run blows up.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_SPECTRAL = np.arange(4, 66, 2)  # even grid sizes for the Fourier/Chebyshev study
N_FD = 2 ** np.arange(2, 14)  # grid sizes for finite differences, 4..8192
N_GIBBS = 32  # grid size of the Gibbs panel
N_ALIAS = 16  # grid size of the de-aliasing check
BURGERS_VISCOSITY = 0.01  # nu in u_t + u u_x = nu u_xx
CHEB_WAVENUMBER = 4.0  # f(x) = exp(x) sin(4 x) on [-1, 1]


def grid(n):
    """n equispaced points on [0, 2 pi)."""
    return 2 * np.pi * np.arange(n) / n


def wavenumbers(n):
    """Integer wavenumbers in FFT order."""
    return np.fft.fftfreq(n, d=1.0 / n)


def fourier_derivative(u):
    """First derivative of periodic samples on [0, 2 pi) by FFT.

    Multiplies each coefficient by i k. For even n the Nyquist coefficient is
    set to zero, because its derivative is not represented on the grid.
    """
    n = u.size
    k = 1j * wavenumbers(n)
    if n % 2 == 0:
        k[n // 2] = 0.0
    return np.real(np.fft.ifft(k * np.fft.fft(u)))


def fourier_differentiation_matrix(n):
    """Dense periodic first-derivative matrix for even n (Trefethen 2000, ch. 3).

    D_ij = 0.5 (-1)^(i-j) cot((x_i - x_j) / 2) for i != j, D_ii = 0.
    """
    i = np.arange(n)
    diff = i[:, None] - i[None, :]
    with np.errstate(divide="ignore"):
        d = 0.5 * (-1.0) ** diff / np.tan(np.pi * diff / n)
    d[i, i] = 0.0
    return d


def fd_derivative(u, order):
    """Periodic central finite differences of order 2 or 4 on [0, 2 pi)."""
    h = 2 * np.pi / u.size
    up1, um1 = np.roll(u, -1), np.roll(u, 1)
    if order == 2:
        return (up1 - um1) / (2 * h)
    if order == 4:
        up2, um2 = np.roll(u, -2), np.roll(u, 2)
        return (-up2 + 8 * up1 - 8 * um1 + um2) / (12 * h)
    raise ValueError("order must be 2 or 4")


def chebyshev(n):
    """Chebyshev points x_j = cos(pi j / n) and differentiation matrix (n + 1 points).

    Follows cheb.m of Trefethen (2000): off-diagonal entries from the
    Lagrange interpolant, diagonal entries from the negative row sums.
    """
    if n == 0:
        return np.zeros((1, 1)), np.array([1.0])
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.ones(n + 1)
    c[0] = c[-1] = 2.0
    c *= (-1.0) ** np.arange(n + 1)
    dx = x[:, None] - x[None, :]
    d = np.outer(c, 1.0 / c) / (dx + np.eye(n + 1))
    d -= np.diag(d.sum(axis=1))
    return d, x


def smooth(x):
    return np.exp(np.sin(x))


def smooth_derivative(x):
    return np.cos(x) * np.exp(np.sin(x))


def kink(x):
    return np.abs(np.sin(x))


def kink_derivative(x):
    return np.sign(np.sin(x)) * np.cos(x)


def cheb_function(x, k=CHEB_WAVENUMBER):
    return np.exp(x) * np.sin(k * x)


def cheb_function_derivative(x, k=CHEB_WAVENUMBER):
    return np.exp(x) * (np.sin(k * x) + k * np.cos(k * x))


def max_error(method, f, df, n):
    x = grid(n)
    return np.max(np.abs(method(f(x)) - df(x)))


def rms_error(method, f, df, n):
    x = grid(n)
    return np.sqrt(np.mean((method(f(x)) - df(x)) ** 2))


def chebyshev_error(n):
    d, x = chebyshev(n)
    return np.max(np.abs(d @ cheb_function(x) - cheb_function_derivative(x)))


def methods():
    return {
        "Fourier spectral": fourier_derivative,
        "central FD, 2nd order": lambda u: fd_derivative(u, 2),
        "central FD, 4th order": lambda u: fd_derivative(u, 4),
    }


def smooth_study():
    out = {}
    for name, method in methods().items():
        n = N_SPECTRAL if name.startswith("Fourier") else N_FD
        out[name] = (
            n,
            np.array([max_error(method, smooth, smooth_derivative, m) for m in n]),
        )
    out["Chebyshev, non-periodic"] = (
        N_SPECTRAL,
        np.array([chebyshev_error(m) for m in N_SPECTRAL]),
    )
    return out


def kink_study():
    """RMS error of the derivative of |sin x|. Odd n keeps grid points off the kinks."""
    n_values = 2 ** np.arange(3, 14) + 1
    return {
        name: (
            n_values,
            np.array([rms_error(m, kink, kink_derivative, n) for n in n_values]),
        )
        for name, m in methods().items()
    }


def pad_product(u_hat, v_hat):
    """Coefficients of u v truncated to n modes, computed on a 3/2 padded grid.

    u_hat, v_hat are numpy FFT coefficients (length n, even). The Nyquist
    mode is assumed zero. Returns length-n FFT coefficients of the product.
    """
    n = u_hat.size
    m = 3 * n // 2
    half = n // 2

    def pad(a):
        b = np.zeros(m, dtype=complex)
        b[:half] = a[:half]
        b[m - half + 1 :] = a[half + 1 :]
        return b * (m / n)

    w_hat = np.fft.fft(np.fft.ifft(pad(u_hat)) * np.fft.ifft(pad(v_hat)))
    out = np.zeros(n, dtype=complex)
    out[:half] = w_hat[:half]
    out[half + 1 :] = w_hat[m - half + 1 :]
    return out * (n / m)


def aliasing_check(n=N_ALIAS):
    """Product of cos(5x) and cos(6x) on n = 16 points.

    The exact product is (cos x + cos 11x) / 2. Wavenumber 11 exceeds the
    Nyquist limit 8 and aliases to 11 - 16 = -5 on the plain grid; with 3/2
    padding the unresolved mode is discarded and only cos x remains.
    Returns the coefficient magnitudes at k = 1 and k = 5 for both products.
    """
    x = grid(n)
    u, v = np.cos(5 * x), np.cos(6 * x)
    plain = np.fft.fft(u * v) / n
    padded = pad_product(np.fft.fft(u), np.fft.fft(v)) / n
    return {
        "plain": (abs(plain[1]), abs(plain[5])),
        "3/2 padded": (abs(padded[1]), abs(padded[5])),
    }


def burgers_start(x):
    return np.sin(x) + 0.5 * np.sin(2 * x + 1)


def burgers(n, dealias, t_end=3.0, dt=0.002, nu=BURGERS_VISCOSITY):
    """Fourier solution of u_t + u u_x = nu u_xx with RK4; returns times and energies.

    The product u u_x is formed on the grid. ``dealias`` keeps only the modes
    below n / 3 (2/3 rule). The run stops when the energy, the mean of u^2 / 2,
    exceeds 100.
    """
    k = wavenumbers(n)
    derivative = 1j * k
    if n % 2 == 0:
        derivative[n // 2] = 0.0
    keep = np.abs(k) < n / 3 if dealias else np.ones(n, dtype=bool)

    def rate(u_hat):
        u = np.fft.ifft(u_hat).real
        u_x = np.fft.ifft(derivative * u_hat).real
        return -np.fft.fft(u * u_x) * keep - nu * k**2 * u_hat

    u_hat = np.fft.fft(burgers_start(grid(n))) * keep
    times, energies = [0.0], [0.5 * np.sum(np.abs(u_hat) ** 2) / n**2]
    for step in range(1, int(round(t_end / dt)) + 1):
        k1 = rate(u_hat)
        k2 = rate(u_hat + 0.5 * dt * k1)
        k3 = rate(u_hat + 0.5 * dt * k2)
        k4 = rate(u_hat + dt * k3)
        u_hat = u_hat + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        times.append(step * dt)
        energies.append(0.5 * np.sum(np.abs(u_hat) ** 2) / n**2)
        if not energies[-1] < 100.0:
            break
    return np.array(times), np.array(energies)


def slopes(n, err):
    return np.log(err[:-1] / err[1:]) / np.log(n[1:] / n[:-1])


STYLES = {
    "Fourier spectral": ("o-", C.blue, "Fourier"),
    "central FD, 2nd order": ("s-", C.orange, "differences, order 2"),
    "central FD, 4th order": ("^-", C.aqua, "differences, order 4"),
    "Chebyshev, non-periodic": ("D--", C.violet, "Chebyshev, not periodic"),
}


def make_figure(smooth_res):
    """Convergence for a smooth function and the derivative of a kinked one."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), constrained_layout=True)
    ax = axes[0]
    for name, (n, err) in smooth_res.items():
        style, color, label = STYLES[name]
        ax.loglog(n, err, style, color=color, ms=4, label=label)
    ax.set(
        title="Smooth function: the spectral error drops off a cliff",
        xlabel="number of points $N$", ylabel="largest error of the derivative",
        ylim=(1e-16, 1e2),
    )  # fmt: skip
    ax.legend(loc="upper right")

    ax = axes[1]
    x_fine = np.linspace(0, 2 * np.pi, 1001)[1:-1]
    exact = kink_derivative(x_fine)
    exact[500 - 1] = np.nan  # break the line at the jump
    ax.plot(x_fine, exact, color=C.blue, lw=3, label="exact")
    x = grid(N_GIBBS)
    for name, style, color, label in (
        ("central FD, 2nd order", "s", C.orange, "differences, order 2"),
        ("Fourier spectral", "o-", C.red, "Fourier"),
    ):
        values = methods()[name](kink(x))
        ax.plot(x, values, style, color=color, ms=4, lw=1.4, label=label)
    ax.set(
        title=r"Slope of $|\sin x|$ on 32 points: Fourier rings everywhere",
        xlabel="$x$", ylabel="derivative", ylim=(-2.1, 1.6),
    )  # fmt: skip
    ax.legend(loc="lower left")
    return fig


def make_aliasing_figure(n=N_ALIAS):
    """A product seen by a coarse grid, and what aliasing does to Burgers' equation."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    ax = axes[0]
    x_fine = np.linspace(0, 2 * np.pi, 1000)
    x = grid(n)
    ax.plot(x_fine, np.cos(5 * x_fine) * np.cos(6 * x_fine), color=C.blue,
            label=r"$\cos5x\,\cos6x$")  # fmt: skip
    ax.plot(x_fine, 0.5 * (np.cos(x_fine) + np.cos(5 * x_fine)), color=C.red, ls="--",
            label=r"$(\cos x + \cos5x)/2$")  # fmt: skip
    ax.plot(x, np.cos(5 * x) * np.cos(6 * x), "o", color=C.ink, label=f"{n} points")
    ax.set(
        title="Two different functions, the same samples",
        xlabel="$x$", ylabel="product", ylim=(-1.1, 1.7),
    )  # fmt: skip
    ax.legend(ncols=3, loc="upper center")

    ax = axes[1]
    for points, dealias, color, label in (
        (512, True, C.blue, "512 points"),
        (64, True, C.orange, "64 points, 2/3 rule"),
        (64, False, C.red, "64 points, aliased"),
    ):
        t, energy = burgers(points, dealias)
        ax.plot(t, energy, color=color, label=label)
    ax.set(
        title="Burgers' equation: aliasing creates energy",
        xlabel="time $t$", ylabel=r"energy, mean of $u^2/2$", ylim=(0, 0.6),
    )  # fmt: skip
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    smooth_res = smooth_study()
    print("Smooth periodic f = exp(sin x), max error of f':")
    for name, (n, err) in smooth_res.items():
        picks = [k for k, m in enumerate(n) if m in (8, 16, 32, 64, 1024, 8192)]
        text = ", ".join(f"N={n[k]}: {err[k]:.2e}" for k in picks)
        print(f"  {name:24s} {text}")
    for name in ("central FD, 2nd order", "central FD, 4th order"):
        n, err = smooth_res[name]
        print(
            f"  {name} observed orders: " + " ".join(f"{p:.2f}" for p in slopes(n, err))
        )
    d = fourier_differentiation_matrix(16)
    x = grid(16)
    print(
        "  differentiation matrix vs FFT, N = 16: "
        f"{np.max(np.abs(d @ smooth(x) - fourier_derivative(smooth(x)))):.1e}"
    )

    kink_res = kink_study()
    print("f = |sin x|, RMS error of f':")
    for name, (n, err) in kink_res.items():
        print(
            f"  {name:24s} N={n[-1]}: {err[-1]:.2e}, convergence rate {slopes(n, err)[-1]:.2f}"
        )

    for label, (a1, a5) in aliasing_check().items():
        print(
            f"cos5x*cos6x on N={N_ALIAS}, {label}: |c_1| = {a1:.3f}, |c_5| = {a5:.3f}"
        )

    for n, dealias in ((512, True), (64, True), (64, False)):
        t, energy = burgers(n, dealias)
        print(
            f"Burgers, N = {n}, 2/3 rule {dealias}: energy {energy[0]:.4f} at the start, "
            f"{energy[-1]:.4g} at t = {t[-1]:.3f}"
        )

    use_note_style()
    finish_figures(
        {
            "spectral_vs_finite_difference.png": make_figure(smooth_res),
            "spectral_aliasing.png": make_aliasing_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
