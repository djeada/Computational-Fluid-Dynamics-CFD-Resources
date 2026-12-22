"""Sparse identification of nonlinear dynamics (SINDy) on Lorenz-system data.

A Lorenz trajectory is integrated with scipy's solve_ivp, light measurement
noise is added, and time derivatives are estimated by central finite
differences. A library of the 20 monomials of degree up to three in (x, y, z)
is regressed onto the derivatives with sequential thresholded least squares
(STLSQ). The figure compares the identified coefficient matrix with the true
one and integrates the identified model from the same initial condition. Two
further figures show how the method fails with noisy data or a badly chosen
threshold, and how models with a small one-step error behave when they are run
forward from their own output.
"""

import sys
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import savgol_filter

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 0
SIGMA, RHO, BETA = 10.0, 28.0, 8.0 / 3.0  # Lorenz parameters
X0 = (-8.0, 8.0, 27.0)  # initial condition
DT = 0.002  # sampling interval (time units)
T_TRAIN = 10.0  # length of the training record
T_TEST = 15.0  # length of the comparison run
NOISE_STD = 0.01  # standard deviation of measurement noise on x, y, z
POLY_ORDER = 3  # highest monomial degree in the library
THRESHOLD = 0.1  # STLSQ sparsity threshold lambda
VARIABLES = ("x", "y", "z")

THRESHOLDS = np.geomspace(1e-3, 30, 28)  # values of lambda scanned
NOISE_LEVELS = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0])  # noise std on x, y, z
N_NOISE_SEEDS = 10  # repetitions per noise level
SMOOTHING_WINDOW = 51  # samples in the Savitzky-Golay window (0.1 time units)

DT_MAP = 0.02  # time step of the learned one-step maps
MAP_DEGREES = (1, 2, 3)  # polynomial degrees of the one-step maps
T_ROLLOUT = 20.0  # length of the rollout [time units]


def lorenz(_t, state, sigma=SIGMA, rho=RHO, beta=BETA):
    """Right-hand side of the Lorenz system."""
    x, y, z = state
    return [sigma * (y - x), x * (rho - z) - y, x * y - beta * z]


def simulate(rhs, x0, t):
    """Integrate dx/dt = rhs(t, x) to the sample times t with tight tolerances."""
    solution = solve_ivp(
        rhs, (t[0], t[-1]), x0, t_eval=t, method="LSODA", rtol=1e-10, atol=1e-10
    )
    return solution.y.T


def library_exponents(n_vars=3, order=POLY_ORDER):
    """Exponent tuples of every monomial up to the given degree, constant first."""
    exponents = []
    for degree in range(order + 1):
        for combo in combinations_with_replacement(range(n_vars), degree):
            powers = [0] * n_vars
            for index in combo:
                powers[index] += 1
            exponents.append(tuple(powers))
    return exponents


def library_names(exponents, variables=VARIABLES):
    """Readable names such as 1, x, xy, z^2 for the library columns."""
    names = []
    for powers in exponents:
        parts = [
            v if p == 1 else f"{v}^{p}" for v, p in zip(variables, powers) if p > 0
        ]
        names.append("".join(parts) or "1")
    return names


def build_library(X, exponents):
    """Theta(X): one column per monomial evaluated on every sample (rows of X)."""
    return np.column_stack(
        [np.prod(X ** np.array(powers), axis=1) for powers in exponents]
    )


def central_difference(X, dt):
    """Fourth-order central differences in the interior, second order at the ends."""
    dX = np.gradient(X, dt, axis=0, edge_order=2)
    dX[2:-2] = (-X[4:] + 8 * X[3:-1] - 8 * X[1:-3] + X[:-4]) / (12 * dt)
    return dX


def stlsq(Theta, dX, threshold=THRESHOLD, max_iter=10):
    """Sequential thresholded least squares (Brunton, Proctor & Kutz 2016).

    Solves Theta Xi ~ dX, then repeatedly zeroes coefficients with magnitude
    below the threshold and refits the remaining ones, column by column.
    """
    Xi = np.linalg.lstsq(Theta, dX, rcond=None)[0]
    for _ in range(max_iter):
        small = np.abs(Xi) < threshold
        Xi[small] = 0.0
        for k in range(dX.shape[1]):
            big = ~small[:, k]
            if big.any():
                Xi[big, k] = np.linalg.lstsq(Theta[:, big], dX[:, k], rcond=None)[0]
        if np.array_equal(small, np.abs(Xi) < threshold):
            break
    return Xi


def true_coefficients(exponents):
    """Coefficient matrix of the Lorenz system in the monomial library."""
    Xi = np.zeros((len(exponents), 3))
    index = {powers: i for i, powers in enumerate(exponents)}
    Xi[index[(1, 0, 0)], 0] = -SIGMA
    Xi[index[(0, 1, 0)], 0] = SIGMA
    Xi[index[(1, 0, 0)], 1] = RHO
    Xi[index[(0, 1, 0)], 1] = -1.0
    Xi[index[(1, 0, 1)], 1] = -1.0
    Xi[index[(1, 1, 0)], 2] = 1.0
    Xi[index[(0, 0, 1)], 2] = -BETA
    return Xi


def identified_rhs(Xi, exponents):
    """Return f(t, state) = Theta(state) Xi for integration with solve_ivp."""

    def rhs(_t, state):
        return (build_library(np.atleast_2d(state), exponents) @ Xi)[0]

    return rhs


@lru_cache(maxsize=1)
def training_record():
    """Noise-free training trajectory, shape (samples, 3)."""
    return simulate(lorenz, X0, np.arange(0.0, T_TRAIN, DT))


def fit_lorenz(noise_std=NOISE_STD, threshold=THRESHOLD, seed=SEED, smooth=False):
    """Generate noisy training data and fit SINDy; return (Xi, exponents).

    With ``smooth`` the states and their derivatives come from local cubic fits
    (Savitzky-Golay) instead of the raw samples and finite differences.
    """
    X = training_record()
    rng = np.random.default_rng(seed)
    X_noisy = X + noise_std * rng.standard_normal(X.shape)
    if smooth:
        kwargs = {"window_length": SMOOTHING_WINDOW, "polyorder": 3, "axis": 0}
        dX = savgol_filter(X_noisy, deriv=1, delta=DT, **kwargs)
        X_noisy = savgol_filter(X_noisy, **kwargs)
    else:
        dX = central_difference(X_noisy, DT)
    exponents = library_exponents()
    Theta = build_library(X_noisy, exponents)
    return stlsq(Theta, dX, threshold), exponents


def model_error(Xi, exponents):
    """Error of the vector field on the clean training states, relative to its size."""
    Theta = build_library(training_record(), exponents)
    truth = Theta @ true_coefficients(exponents)
    return float(np.linalg.norm(Theta @ Xi - truth) / np.linalg.norm(truth))


def threshold_study(noise_std=0.1, thresholds=THRESHOLDS):
    """Number of terms and error of the vector field for each threshold."""
    fits = [fit_lorenz(noise_std, lam, smooth=True) for lam in thresholds]
    terms = np.array([np.count_nonzero(Xi) for Xi, _ in fits])
    errors = np.array([model_error(Xi, exponents) for Xi, exponents in fits])
    return terms, errors


def noise_study(levels=NOISE_LEVELS, seeds=N_NOISE_SEEDS):
    """Number of runs, out of ``seeds``, that find exactly the seven true terms."""
    hits = {False: [], True: []}
    for smooth, counts in hits.items():
        for level in levels:
            found = 0
            for seed in range(seeds):
                Xi, exponents = fit_lorenz(level, seed=seed, smooth=smooth)
                truth = true_coefficients(exponents)
                found += np.array_equal(Xi != 0, truth != 0)
            counts.append(found)
    return np.array(hits[False]), np.array(hits[True])


def fit_map(X, degree):
    """Least-squares polynomial map x_{k+1} = Theta(x_k) W; degree 1 is DMD plus
    a constant."""
    exponents = library_exponents(order=degree)
    Theta = build_library(X[:-1], exponents)
    scale = np.linalg.norm(Theta, axis=0)
    W = np.linalg.lstsq(Theta / scale, X[1:], rcond=None)[0] / scale[:, None]
    return W, exponents


def rollout_study(degrees=MAP_DEGREES):
    """One-step errors and rollouts of maps fitted to noise-free data."""
    t = np.arange(0.0, 100.0, DT_MAP)
    X = simulate(lorenz, X0, t)
    n_train = X.shape[0] // 2
    test = X[n_train:]
    n_roll = round(T_ROLLOUT / DT_MAP) + 1
    spread = np.sqrt(np.mean((test - test.mean(0)) ** 2))
    result = {"t": t[:n_roll], "truth": test[:n_roll], "one_step": {}, "rollout": {}}
    for degree in degrees:
        W, exponents = fit_map(X[:n_train], degree)
        one_step = build_library(test[:-1], exponents) @ W
        error = np.sqrt(np.mean((one_step - test[1:]) ** 2)) / spread
        states = [test[0]]
        for _ in range(n_roll - 1):
            states.append((build_library(states[-1][None], exponents) @ W)[0])
        result["one_step"][degree] = float(error)
        result["rollout"][degree] = np.array(states)
    return result


def plot_coefficients(ax, Xi, names, title):
    limit = 30.0
    ax.imshow(Xi, cmap="RdBu_r", vmin=-limit, vmax=limit, aspect="auto")
    for (i, k), value in np.ndenumerate(Xi):
        if value != 0.0:
            colour = "w" if abs(value) > 0.6 * limit else C.ink
            ax.text(
                k, i, f"{value:.3f}", ha="center", va="center", fontsize=10, c=colour
            )
    ax.set_xticks(range(3), [rf"$\dot {v}$" for v in VARIABLES])
    ax.set_yticks(range(len(names)), [f"${n}$" for n in names], fontsize=10)
    ax.set_xticks(np.arange(-0.5, 3), minor=True)
    ax.set_yticks(np.arange(-0.5, len(names)), minor=True)
    ax.grid(False)
    ax.grid(which="minor", color="0.88", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    ax.set_title(title)


def make_figure(Xi_true, Xi, exponents, t, X_true, X_model):
    names = library_names(exponents)
    fig = plt.figure(figsize=(13, 9.5), layout="constrained")
    grid = fig.add_gridspec(2, 4, height_ratios=[1.35, 1])
    plot_coefficients(fig.add_subplot(grid[0, 0]), Xi_true, names, "True")
    plot_coefficients(fig.add_subplot(grid[0, 1]), Xi, names, "Identified")

    ax = fig.add_subplot(grid[0, 2:])
    ax.plot(X_true[:, 0], X_true[:, 2], color=C.gray, lw=0.9, label="Lorenz system")
    ax.plot(X_model[:, 0], X_model[:, 2], color=C.orange, lw=0.9, label="found model")
    ax.set(xlabel="$x$", ylabel="$z$", title="Both run on the same attractor")
    ax.legend(loc="upper center")

    ax = fig.add_subplot(grid[1, :])
    ax.plot(t, X_true[:, 0], color=C.gray, label="Lorenz system")
    ax.plot(t, X_model[:, 0], "--", color=C.orange, label="found model")
    ax.set(
        xlabel="time $t$",
        ylabel="$x(t)$",
        title="The two runs part visibly at about $t = 7$",
        ylim=(-21, 25),
    )
    ax.legend(loc="upper left", ncol=2)
    return fig


def plot_pitfalls():
    terms, errors = threshold_study()
    raw, smoothed = noise_study()
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), layout="constrained")
    axs[0].semilogx(THRESHOLDS, terms, "o-", ms=5, color=C.blue)
    axs[0].axhline(7, color=C.gray, ls=":")
    axs[0].text(THRESHOLDS[-1], 8.5, "7 true terms", color=C.gray, ha="right")
    axs[0].set(
        ylabel="terms in the model", title="The threshold sets the length", ylim=(0, 62)
    )
    axs[1].loglog(THRESHOLDS, errors, "o-", ms=5, color=C.red)
    axs[1].set(
        ylabel="relative error of $f(x)$", title="Too high, and the physics goes"
    )
    for ax in axs[:2]:
        ax.axvspan(*good_thresholds(terms), color=C.light, alpha=0.6, lw=0)
        ax.set_xlabel(r"threshold $\lambda$")
    axs[2].semilogx(NOISE_LEVELS, raw, "o-", color=C.orange, label="finite differences")
    axs[2].semilogx(
        NOISE_LEVELS, smoothed, "s-", color=C.blue, label="local cubic fits"
    )
    axs[2].set(
        xlabel="noise on $x$, $y$, $z$ (standard deviation)",
        ylabel=f"correct models out of {N_NOISE_SEEDS}",
        title="Noise spoils the derivatives",
        ylim=(-0.5, 12.5),
        yticks=range(0, 11, 2),
    )
    axs[2].legend(loc="upper right")
    return fig


def good_thresholds(terms, thresholds=THRESHOLDS):
    """Range of scanned thresholds that keep exactly seven terms."""
    keep = thresholds[terms == 7]
    return keep.min(), keep.max()


def plot_rollout(study):
    fig, axs = plt.subplots(
        2, 1, figsize=(12, 7), layout="constrained", sharex=True, height_ratios=[1, 1]
    )
    t, truth = study["t"], study["truth"]
    for ax, degree, colour in zip(axs, (1, 2), (C.orange, C.blue)):
        error = 100 * study["one_step"][degree]
        ax.plot(t, truth[:, 0], color=C.gray, lw=1.6, label="Lorenz system")
        ax.plot(
            t,
            study["rollout"][degree][:, 0],
            color=colour,
            label="model fed with its own output",
        )
        kind = "Linear" if degree == 1 else "Quadratic"
        ax.set(
            ylabel="$x(t)$",
            ylim=(-21, 27),
            title=f"{kind} map: one-step error {error:.2g}%",
        )
        ax.legend(loc="upper right", ncol=2)
    axs[1].set_xlabel("time since the start of the forecast")
    return fig


def divergence_time(t, X_true, X_model, tolerance=1.0):
    """First time at which the two trajectories differ by more than tolerance."""
    distance = np.linalg.norm(X_true - X_model, axis=1)
    beyond = np.nonzero(distance > tolerance)[0]
    return t[beyond[0]] if beyond.size else np.inf


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    Xi, exponents = fit_lorenz()
    Xi_true = true_coefficients(exponents)
    t = np.arange(0.0, T_TEST, DT)
    X_true = simulate(lorenz, X0, t)
    X_model = simulate(identified_rhs(Xi, exponents), X0, t)

    names = library_names(exponents)
    print("identified model:")
    for k, variable in enumerate(VARIABLES):
        terms = [f"{Xi[i, k]:+.4f} {n}" for i, n in enumerate(names) if Xi[i, k]]
        print(f"  d{variable}/dt = {' '.join(terms)}")
    error = np.abs(Xi - Xi_true)[Xi_true != 0] / np.abs(Xi_true[Xi_true != 0])
    print(f"active terms: {np.count_nonzero(Xi)} (true: {np.count_nonzero(Xi_true)})")
    print(f"largest relative coefficient error: {error.max():.2e}")
    print(
        f"trajectories separate by > 1 at t = {divergence_time(t, X_true, X_model):.2f}"
    )

    terms, errors = threshold_study()
    print("threshold scan with noise 0.1:")
    for lam, n, e in zip(THRESHOLDS, terms, errors):
        print(f"  lambda {lam:7.4f}: {n:2d} terms, vector-field error {100 * e:.3g}%")
    raw, smoothed = noise_study()
    print("correct structure, noise levels", NOISE_LEVELS)
    print("  finite differences", raw, " local fits", smoothed)
    study = rollout_study()
    for degree in MAP_DEGREES:
        apart = divergence_time(study["t"], study["truth"], study["rollout"][degree])
        print(
            f"one-step map of degree {degree}: error "
            f"{100 * study['one_step'][degree]:.3g}%, off by > 1 at t = {apart:.2f}"
        )

    use_note_style()
    figures = {
        "sindy_lorenz.png": make_figure(Xi_true, Xi, exponents, t, X_true, X_model),
        "sindy_pitfalls.png": plot_pitfalls(),
        "one_step_and_rollout.png": plot_rollout(study),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
