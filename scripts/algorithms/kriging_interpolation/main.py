"""Ordinary kriging of the Forrester function with a cubic correlation function.

Samples y(x) = (6x - 2)^2 sin(12x - 4) at nine equally spaced points in [0, 1],
estimates the correlation parameter theta of a compactly supported cubic
correlation function by maximizing the concentrated log-likelihood, and compares
the kriging predictor and its +/- 2 sigma band for theta below, at and above the
maximum-likelihood value. A second figure draws random functions from the Gaussian
process before and after it has seen the samples, and a third shows a five-sample
model whose confidence band is wrong because the samples miss a valley.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

N_SAMPLES = 9  # training points, equally spaced in [0, 1]
N_PREDICT = 501  # prediction points in [0, 1]
THETA_GRID = np.linspace(0.5, 10.0, 1901)  # theta values for the likelihood scan
THETA_COMPARE = (1.75, 5.0)  # theta values compared with the MLE
X_MISSED = np.array([0.0, 0.25, 0.4, 0.55, 1.0])  # samples that miss the valley
SEED = 4


def test_function(x):
    """Forrester function y(x) = (6x - 2)^2 sin(12x - 4)."""
    return (6.0 * x - 2.0) ** 2 * np.sin(12.0 * x - 4.0)


def cubic_correlation(h, theta):
    """Cubic correlation with support |h| < 1/theta, in xi = theta |h|.

    R = 1 - 6 xi^2 + 6 xi^3 for xi < 0.5, 2 (1 - xi)^3 for 0.5 <= xi < 1, else 0.
    """
    xi = theta * np.abs(h)
    return np.where(
        xi < 0.5,
        1.0 - 6.0 * xi**2 + 6.0 * xi**3,
        np.where(xi < 1.0, 2.0 * (1.0 - xi) ** 3, 0.0),
    )


def fit(x_data, y_data, theta):
    """Return the ordinary kriging quantities for a given theta.

    beta = 1^T R^-1 y / 1^T R^-1 1, sigma^2 = (y - beta)^T R^-1 (y - beta) / n
    and the concentrated log-likelihood -(n/2) ln sigma^2 - (1/2) ln det R.
    """
    n = len(x_data)
    corr = cubic_correlation(x_data[:, None] - x_data[None, :], theta)
    chol = np.linalg.cholesky(corr)
    ones = np.ones(n)
    r_inv_1 = np.linalg.solve(corr, ones)
    beta = r_inv_1 @ y_data / (r_inv_1 @ ones)
    weights = np.linalg.solve(corr, y_data - beta)
    sigma2 = (y_data - beta) @ weights / n
    log_lik = -0.5 * n * np.log(sigma2) - np.sum(np.log(np.diag(chol)))
    return {
        "theta": theta,
        "corr": corr,
        "beta": beta,
        "sigma2": sigma2,
        "weights": weights,
        "r_inv_1": r_inv_1,
        "log_lik": log_lik,
    }


def maximum_likelihood_theta(x_data, y_data, thetas=THETA_GRID):
    """Scan the concentrated log-likelihood and return (thetas, values, best)."""
    values = np.array([fit(x_data, y_data, t)["log_lik"] for t in thetas])
    return thetas, values, thetas[int(np.argmax(values))]


def predict(x_new, x_data, model):
    """Kriging predictor and MSE at x_new.

    y_hat = beta + r^T R^-1 (y - beta),
    MSE = sigma^2 (1 - r^T R^-1 r + (1 - 1^T R^-1 r)^2 / 1^T R^-1 1).
    """
    r = cubic_correlation(x_new[:, None] - x_data[None, :], model["theta"])
    y_hat = model["beta"] + r @ model["weights"]
    r_inv_r = np.linalg.solve(model["corr"], r.T)
    u = 1.0 - model["r_inv_1"] @ r.T
    mse = model["sigma2"] * (
        1.0 - np.sum(r.T * r_inv_r, axis=0) + u**2 / np.sum(model["r_inv_1"])
    )
    return y_hat, np.maximum(mse, 0.0)


def rmse(x_fine, y_hat):
    return np.sqrt(np.mean((y_hat - test_function(x_fine)) ** 2))


def draw_functions(x, theta, sigma2, n, rng, x_data=None, y_data=None):
    """Random functions of the Gaussian process, conditioned on data if given.

    Conditioning by kriging: a free draw plus the simple-kriging interpolant of
    the difference between the data and that draw at the sample points.
    """
    points = x if x_data is None else np.concatenate([x, x_data])
    corr = cubic_correlation(points[:, None] - points[None, :], theta)
    values, vectors = np.linalg.eigh(corr)
    root = vectors * np.sqrt(np.clip(values, 0, None))
    draws = np.sqrt(sigma2) * (root @ rng.standard_normal((len(points), n)))
    if x_data is None:
        return draws
    free, at_data = draws[: len(x)], draws[len(x) :]
    corr = cubic_correlation(x_data[:, None] - x_data[None, :], theta)
    r = cubic_correlation(x[:, None] - x_data[None, :], theta)
    return free + r @ np.linalg.solve(corr, y_data[:, None] - at_data)


def draw_prediction(ax, x_data, y_data, x_fine, model, color=C.blue):
    """Truth, predictor, band and samples in one panel."""
    y_hat, mse = predict(x_fine, x_data, model)
    band = 2.0 * np.sqrt(mse)
    ax.fill_between(x_fine, y_hat - band, y_hat + band, color=color, alpha=0.18, lw=0,
                    label=r"$\hat{y} \pm 2\hat{s}$")  # fmt: skip
    ax.plot(x_fine, test_function(x_fine), color=C.ink, lw=2, label="true function")
    ax.plot(x_fine, y_hat, color=color, ls="--", label=r"prediction $\hat{y}$")
    ax.plot(x_data, y_data, "o", color=C.ink, ms=7, zorder=5, label="samples")
    ax.set(ylim=(-14, 22), xlabel="$x$", ylabel="$y$")
    return y_hat


def plot_results(x_data, y_data, x_fine, scan, models):
    """Likelihood of theta and the predictions below, at and above its maximum."""
    thetas, values, best = scan
    fig, axs = plt.subplots(2, 2, figsize=(12, 8.6))
    ax = axs[0, 0]
    ax.plot(thetas, values, color=C.ink)
    colors = (C.orange, C.blue, C.aqua)
    for model, color in zip(models, colors):
        ax.plot(model["theta"], model["log_lik"], "o", color=color, ms=9)
    ax.annotate(rf"best: $\theta = {best:.2f}$", (best, values.max()), (30, -4),
                textcoords="offset points", color=C.blue)  # fmt: skip
    ax.set(xlabel=r"correlation parameter $\theta$", ylabel=r"log-likelihood $\ln L_c$",
           title="The data choose the correlation length")  # fmt: skip
    names = ("Too long a correlation", "Maximum likelihood", "Too short a correlation")
    for ax, model, color, name in zip(axs.ravel()[1:], models, colors, names):
        y_hat = draw_prediction(ax, x_data, y_data, x_fine, model, color)
        ax.set_title(
            rf"{name}: $\theta = {model['theta']:.2f}$, RMS error {rmse(x_fine, y_hat):.2f}"
        )
        ax.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_process(x_data, y_data, x_fine, model, seed=SEED):
    """Random functions before and after conditioning on four samples."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
    rng = np.random.default_rng(seed)
    beta, sigma = model["beta"], np.sqrt(model["sigma2"])
    keep = slice(0, None, 2)
    few_x, few_y = x_data[keep], y_data[keep]
    ramp = BLUES(np.linspace(0.35, 1, 6))
    before = beta + draw_functions(x_fine, model["theta"], model["sigma2"], 6, rng)
    after = beta + draw_functions(x_fine, model["theta"], model["sigma2"], 6, rng,
                                  few_x, few_y - beta)  # fmt: skip
    for ax, draws, title in zip(
        axes, (before, after), ("Before any run", "After five runs")
    ):
        for curve, color in zip(draws.T, ramp):
            ax.plot(x_fine, curve, color=color, lw=1.5)
        ax.set(xlabel="$x$", title=title, ylim=(-22, 28))
    axes[0].axhspan(beta - 2 * sigma, beta + 2 * sigma, color=C.light, alpha=0.4, lw=0)
    axes[0].text(0.02, beta + 2 * sigma + 0.8, r"$\beta \pm 2\sigma$", color=C.gray)
    axes[1].plot(few_x, few_y, "o", color=C.ink, ms=8, zorder=5)
    axes[0].set_ylabel("$y$")
    fig.tight_layout()
    return fig


def plot_missed_valley(x_fine):
    """Five samples that miss the valley: a confident and wrong model."""
    y = test_function(X_MISSED)
    model = fit(X_MISSED, y, maximum_likelihood_theta(X_MISSED, y)[2])
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    y_hat = draw_prediction(ax, X_MISSED, y, x_fine, model)
    ax.set_title(f"Samples that miss the valley: RMS error {rmse(x_fine, y_hat):.2f}")
    ax.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig, model


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    use_note_style()

    x_data = np.linspace(0.0, 1.0, N_SAMPLES)
    y_data = test_function(x_data)
    x_fine = np.linspace(0.0, 1.0, N_PREDICT)

    scan = maximum_likelihood_theta(x_data, y_data)
    thetas = sorted((*THETA_COMPARE, scan[2]))
    models = [fit(x_data, y_data, t) for t in thetas]
    print(" theta    ln L    beta   sigma^2   RMSE   max |error|")
    for model in models:
        y_hat, _ = predict(x_fine, x_data, model)
        err = np.abs(y_hat - test_function(x_fine))
        print(
            f"{model['theta']:6.3f}  {model['log_lik']:6.2f}  {model['beta']:5.2f}"
            f"  {model['sigma2']:7.2f}  {rmse(x_fine, y_hat):5.3f}  {err.max():6.3f}"
        )

    fig = plot_results(x_data, y_data, x_fine, scan, models)
    missed, model = plot_missed_valley(x_fine)
    y_hat, mse = predict(x_fine, X_MISSED, model)
    outside = np.abs(y_hat - test_function(x_fine)) > 2 * np.sqrt(mse)
    print(
        f"missed valley: theta = {model['theta']:.2f}, RMSE {rmse(x_fine, y_hat):.2f}, "
        f"truth outside the band for {100 * outside.mean():.0f}% of the interval"
    )
    best = models[thetas.index(scan[2])]
    figures = {
        "kriging_interpolation.png": fig,
        "gaussian_process_draws.png": plot_process(x_data, y_data, x_fine, best),
        "kriging_missed_valley.png": missed,
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
