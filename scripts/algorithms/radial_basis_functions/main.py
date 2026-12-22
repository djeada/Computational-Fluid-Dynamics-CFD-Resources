"""Radial basis function (RBF) interpolation with six kernels, written in numpy.

Interpolates eight equally spaced samples of the Forrester function
y(x) = (6x - 2)^2 sin(12x - 4) on [0, 1] with the Gaussian, multiquadric,
inverse multiquadric and Wendland C2 kernels (plain interpolation) and with the
thin-plate spline and cubic kernels (augmented with a linear polynomial tail).
The left panel shows the interpolants, the right panel their pointwise error.
Further figures compare a quadratic, a degree-7 polynomial and an RBF through the
same samples, interpolate and smooth noisy data, and measure how the error
depends on the number of samples in one to eight dimensions.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

N_SAMPLES = 8  # equally spaced samples on [0, 1], spacing 1/7
N_PREDICT = 1001  # evaluation points on [0, 1]
EPSILON = 5.0  # shape parameter of the Gaussian, MQ and IMQ kernels [1/length]
WENDLAND_SUPPORT = 0.4  # support radius of the Wendland kernel [length]
N_NOISY = 30  # samples of the smoothing example
NOISE_STD = 1.0  # standard deviation of the artificial noise
SMOOTHING = np.logspace(-4, 1, 41)  # values of lambda searched
DIMENSIONS = (1, 2, 4, 8)
SIZES = (16, 32, 64, 128, 256, 512)  # samples in the dimension study
N_NOISE_DRAWS = 50  # repetitions of the smoothing example
N_REPEATS = 5  # random designs averaged in the dimension study
SEED = 2


def test_function(x):
    """Forrester function y(x) = (6x - 2)^2 sin(12x - 4)."""
    return (6.0 * x - 2.0) ** 2 * np.sin(12.0 * x - 4.0)


def thin_plate(r):
    """phi(r) = r^2 ln r with phi(0) = 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(r > 0.0, r**2 * np.log(np.where(r > 0.0, r, 1.0)), 0.0)


# name -> (phi(r), degree of the polynomial tail, -1 for none)
KERNELS = {
    "Gaussian": (lambda r: np.exp(-((EPSILON * r) ** 2)), -1),
    "multiquadric": (lambda r: np.sqrt(1.0 + (EPSILON * r) ** 2), -1),
    "inverse multiquadric": (lambda r: 1.0 / np.sqrt(1.0 + (EPSILON * r) ** 2), -1),
    "Wendland C2": (
        lambda r: (
            np.maximum(1.0 - r / WENDLAND_SUPPORT, 0.0) ** 4
            * (4.0 * r / WENDLAND_SUPPORT + 1.0)
        ),
        -1,
    ),
    "thin-plate spline + linear": (thin_plate, 1),
    "cubic + linear": (lambda r: r**3, 1),
}


def polynomial_matrix(x, degree):
    """Columns 1, x, ..., x^degree evaluated at the 1D points x."""
    return np.vander(x, degree + 1, increasing=True)


def fit_rbf(x, y, phi, degree=-1):
    """Solve [[A, P], [P^T, 0]] [w; c] = [y; 0] with A_ij = phi(|x_i - x_j|).

    Without a polynomial tail (degree = -1) this is A w = y.
    """
    a = phi(np.abs(x[:, None] - x[None, :]))
    if degree < 0:
        return np.linalg.solve(a, y), np.zeros(0)
    p = polynomial_matrix(x, degree)
    m = p.shape[1]
    system = np.block([[a, p], [p.T, np.zeros((m, m))]])
    sol = np.linalg.solve(system, np.concatenate([y, np.zeros(m)]))
    return sol[: len(x)], sol[len(x) :]


def evaluate_rbf(x_new, x, weights, coeffs, phi, degree=-1):
    """s(x) = sum_i w_i phi(|x - x_i|) + sum_k c_k x^k."""
    s = phi(np.abs(x_new[:, None] - x[None, :])) @ weights
    if degree >= 0:
        s = s + polynomial_matrix(x_new, degree) @ coeffs
    return s


def interpolate_all(x, y, x_new):
    """Return {kernel name: interpolant on x_new} for every kernel."""
    out = {}
    for name, (phi, degree) in KERNELS.items():
        w, c = fit_rbf(x, y, phi, degree)
        out[name] = evaluate_rbf(x_new, x, w, c, phi, degree)
    return out


def leave_one_out(matrix, rhs):
    """All leave-one-out residuals from one inverse (Rippa, 1999)."""
    inverse = np.linalg.inv(matrix)
    return (inverse @ rhs) / np.diag(inverse)


def smooth_noisy_data(seed=SEED):
    """Interpolate and smooth noisy samples; lambda minimizes the LOO error.

    The Wendland kernel is used because its matrix is well conditioned, so that
    lambda = 0 really interpolates instead of being smoothed by round-off.
    """
    rng = np.random.default_rng(seed)
    x = (np.arange(N_NOISY) + rng.random(N_NOISY)) / N_NOISY
    y = test_function(x) + NOISE_STD * rng.standard_normal(N_NOISY)
    a = KERNELS["Wendland C2"][0](np.abs(x[:, None] - x[None, :]))
    loo = [
        np.sqrt(np.mean(leave_one_out(a + s * np.eye(N_NOISY), y) ** 2))
        for s in SMOOTHING
    ]
    best = SMOOTHING[int(np.argmin(loo))]
    fits = {
        name: np.linalg.solve(a + value * np.eye(N_NOISY), y)
        for name, value in (("interpolated", 0.0), ("smoothed", best))
    }
    return x, y, fits, np.array(loo), best


def noisy_errors(x, fits, x_new):
    """RMS error against the noise-free function for both fits."""
    phi = KERNELS["Wendland C2"][0]
    truth = test_function(x_new)
    return {
        name: np.sqrt(
            np.mean((evaluate_rbf(x_new, x, w, np.zeros(0), phi) - truth) ** 2)
        )
        for name, w in fits.items()
    }


def wave(x):
    """All d inputs matter equally: sum of sin(2 pi x_k), scaled to variance 1/2."""
    return np.sum(np.sin(2 * np.pi * x), axis=1) / np.sqrt(x.shape[1])


def dimension_error(d, n, rng, n_test=2000):
    """Error / spread of a cubic RBF with linear tail on a random Latin hypercube."""
    x = np.stack([rng.permutation(n) + rng.random(n) for _ in range(d)], axis=1) / n
    x_new = rng.random((n_test, d))
    distance = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    p = np.column_stack([np.ones(n), x])
    system = np.block([[distance**3, p], [p.T, np.zeros((d + 1, d + 1))]])
    solution = np.linalg.solve(system, np.r_[wave(x), np.zeros(d + 1)])
    to_new = np.linalg.norm(x_new[:, None, :] - x[None, :, :], axis=-1)
    s = np.column_stack([to_new**3, np.ones(n_test), x_new]) @ solution
    return np.sqrt(np.mean((s - wave(x_new)) ** 2)) / np.sqrt(0.5)


def dimension_study(seed=SEED):
    """Median error for each dimension and sample count."""
    rng = np.random.default_rng(seed)
    return {
        d: [
            np.median([dimension_error(d, n, rng) for _ in range(N_REPEATS)])
            for n in SIZES
        ]
        for d in DIMENSIONS
    }


def compare_families(x, y, x_new):
    """Quadratic least squares, degree-7 polynomial and cubic RBF on x_new."""
    fits = {
        f"polynomial, degree {k}": np.polyval(np.polyfit(x, y, k), x_new)
        for k in (2, 7)
    }
    phi, degree = KERNELS["Gaussian"]
    fits["Gaussian RBF"] = evaluate_rbf(x_new, x, *fit_rbf(x, y, phi, degree), phi)
    return fits


def plot_interpolants(x, y, x_new, results):
    """Four of the six kernels, and the errors of all of them as bars."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1.3, 1]}
    )
    truth = test_function(x_new)
    ax1.plot(x_new, truth, color=C.ink, lw=2.5, label="true function")
    shown = {
        "Gaussian": (C.blue, "--"),
        "cubic + linear": (C.orange, "-"),
        "Wendland C2": (C.aqua, "-."),
    }
    for name, (color, line) in shown.items():
        ax1.plot(x_new, results[name], ls=line, color=color, lw=1.8, label=name)
    ax1.plot(x, y, "o", color=C.ink, ms=7, zorder=5, label="samples")
    ax1.set(xlabel="$x$", ylabel="$y$", ylim=(-9, 17), title="Three of the six kernels")
    ax1.legend(loc="upper left", fontsize=11)
    errors = {n: np.sqrt(np.mean((s - truth) ** 2)) for n, s in results.items()}
    names = sorted(errors, key=errors.get, reverse=True)
    colors = [shown.get(n, (C.light, ""))[0] for n in names]
    bars = ax2.barh(names, [errors[n] for n in names], color=colors, height=0.65)
    ax2.bar_label(bars, fmt="%.2f", padding=4)
    ax2.set(
        xlabel="RMS error between the samples",
        title="Best and worst differ by 2.7",
        xlim=(0, 0.95),
    )
    ax2.grid(False, axis="y")
    fig.tight_layout()
    return fig


def plot_families(x, y, x_new, fits):
    """A stiff polynomial, an over-flexible one, and an RBF."""
    fig, ax = plt.subplots(figsize=(9, 4.8))
    truth = test_function(x_new)
    ax.plot(x_new, truth, color=C.ink, lw=2.5, label="true function")
    for (name, s), color in zip(fits.items(), (C.orange, C.red, C.blue)):
        error = np.sqrt(np.mean((s - truth) ** 2))
        ax.plot(x_new, s, color=color, ls="--", label=f"{name}: RMS error {error:.2f}")
    ax.plot(x, y, "o", color=C.ink, ms=7, zorder=5, label="8 samples")
    ax.set(
        xlabel="$x$", ylabel="$y$", ylim=(-12, 20), title="Same data, three surrogates"
    )
    ax.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_noise(x, y, fits, loo, best, x_new):
    """Interpolating noise against smoothing it, and the choice of lambda."""
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13, 4.8), gridspec_kw={"width_ratios": [1.4, 1]}
    )
    phi = KERNELS["Wendland C2"][0]
    errors = noisy_errors(x, fits, x_new)
    truth = test_function(x_new)
    ax1.plot(x_new, truth, color=C.ink, lw=2.5, label="true function")
    for (name, weights), color in zip(fits.items(), (C.red, C.blue)):
        s = evaluate_rbf(x_new, x, weights, np.zeros(0), phi)
        ax1.plot(
            x_new, s, color=color, lw=1.8, label=f"{name}: RMS error {errors[name]:.2f}"
        )
    ax1.plot(x, y, "o", color=C.gray, ms=5, zorder=5, label="noisy samples")
    ax1.set(
        xlabel="$x$",
        ylabel="$y$",
        ylim=(-14, 17),
        title="An interpolant believes the noise",
    )
    ax1.legend(loc="upper left", fontsize=11)
    ax2.loglog(SMOOTHING, loo, color=C.blue)
    ax2.plot(best, loo.min(), "o", color=C.red, ms=8)
    ax2.annotate(rf"$\lambda = {best:.2g}$", (best, loo.min()), (0, 14),
                 textcoords="offset points", ha="center", color=C.red)  # fmt: skip
    ax2.set(xlabel=r"smoothing $\lambda$", ylabel="leave-one-out error",
            title="Cross-validation finds the amount")  # fmt: skip
    fig.tight_layout()
    return fig


def plot_dimensions(study):
    """Error against the number of samples for one to eight inputs."""
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    for (d, errors), color in zip(study.items(), (C.blue, C.aqua, C.orange, C.red)):
        ax.loglog(SIZES, errors, "o-", color=color)
        ax.text(
            SIZES[-1] * 1.08,
            errors[-1],
            f"{d} input{'s' * (d > 1)}",
            va="center",
            color=color,
        )
    ax.axhline(1, color=C.gray, ls=":", lw=1.2)
    ax.text(SIZES[2], 1.12, "no better than the mean value", color=C.gray, fontsize=10)
    ax.set_xticks(SIZES, [str(n) for n in SIZES])
    ax.minorticks_off()
    ax.set(xlabel="number of samples N", ylabel="RMS error / spread of the function",
           title="Every further input makes samples count for less", xlim=(14, 900))  # fmt: skip
    fig.tight_layout()
    return fig


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    use_note_style()

    x = np.linspace(0.0, 1.0, N_SAMPLES)
    y = test_function(x)
    x_new = np.linspace(0.0, 1.0, N_PREDICT)
    results = interpolate_all(x, y, x_new)
    truth = test_function(x_new)
    print("kernel                       RMSE    max |error|")
    for name, s in results.items():
        err = np.abs(s - truth)
        print(f"{name:27s}  {np.sqrt(np.mean(err**2)):6.3f}  {err.max():6.3f}")

    fits = compare_families(x, y, x_new)
    for name, s in fits.items():
        print(f"{name}: RMS error {np.sqrt(np.mean((s - truth) ** 2)):.3f}")
    noisy = smooth_noisy_data()
    print(f"noisy data: lambda = {noisy[-1]:.3g}, LOO error {noisy[3].min():.3f}")
    for name, error in noisy_errors(noisy[0], noisy[2], x_new).items():
        print(f"  {name}: RMS error {error:.3f}")
    draws = [smooth_noisy_data(seed) for seed in range(N_NOISE_DRAWS)]
    errors = [noisy_errors(d[0], d[2], x_new) for d in draws]
    for name in errors[0]:
        median = np.median([e[name] for e in errors])
        print(f"  {name}: median RMS error {median:.3f} over {N_NOISE_DRAWS} draws")
    study = dimension_study()
    print("error / spread for N =", SIZES)
    for d, errors in study.items():
        print(f"  d = {d}: " + "  ".join(f"{e:.2g}" for e in errors))

    figures = {
        "radial_basis_functions.png": plot_interpolants(x, y, x_new, results),
        "surrogate_families.png": plot_families(x, y, x_new, fits),
        "rbf_noisy_data.png": plot_noise(*noisy, x_new),
        "curse_of_dimensionality.png": plot_dimensions(study),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
