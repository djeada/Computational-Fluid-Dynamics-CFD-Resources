"""Hierarchical kriging of the Forrester function from low- and high-fidelity data.

The high-fidelity function is f_h(x) = (6x - 2)^2 sin(12x - 4) on [0, 1] and the
low-fidelity function is f_l(x) = A f_h(x) + B (x - 0.5) - C with A = 0.5,
B = 10, C = -5 (Forrester, Sobester and Keane, 2007). An ordinary kriging model
of 11 low-fidelity samples becomes the trend of a kriging model of the few
high-fidelity samples, scaled by a factor beta_0 (Han and Goertz, 2012). The
figure compares this hierarchical kriging (HK) model with ordinary kriging of the
high-fidelity samples alone: predictions with +/- 2 sigma bands for the classic
four-sample case, and the test RMSE against the number of high-fidelity samples
averaged over random Latin hypercube designs. A second figure repeats the study
with a low-fidelity model whose valley sits in the wrong place, as when a coarse
solver predicts stall at the wrong angle.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

A, B, C_LOW = 0.5, 10.0, -5.0  # low-fidelity constants of Forrester et al. (2007)
N_LF = 11  # low-fidelity samples, equally spaced on [0, 1]
X_HF_CLASSIC = np.array([0.0, 0.4, 0.6, 1.0])  # high-fidelity design of the paper
N_HF_RANGE = range(3, 13)  # high-fidelity sample counts in the RMSE study
N_SEEDS = 20  # random high-fidelity designs per sample count
N_TEST = 501  # test points for the RMSE
LOG10_THETA_BOUNDS = (-2.0, 3.0)  # search range of log10(theta)
NUGGET = 1e-10  # added to the diagonal of R for round-off only
SHIFT = 0.1  # displacement of the misleading low-fidelity model
FIXED_THETA = 1e-2  # smoothest correlation in the search range
SEED = 0


def f_high(x):
    """High-fidelity Forrester function (6x - 2)^2 sin(12x - 4)."""
    return (6.0 * x - 2.0) ** 2 * np.sin(12.0 * x - 4.0)


def f_low(x):
    """Low-fidelity function A f_h(x) + B (x - 0.5) - C."""
    return A * f_high(x) + B * (x - 0.5) - C_LOW


def f_shifted(x):
    """A misleading low-fidelity model: the right shape in the wrong place."""
    return f_high(x - SHIFT)


def gaussian_correlation(xa, xb, theta):
    """R_ij = exp(-theta (xa_i - xb_j)^2) for 1D sample arrays."""
    return np.exp(-theta * (xa[:, None] - xb[None, :]) ** 2)


class Kriging:
    """Kriging with a one-column trend: ordinary (trend 1) or hierarchical.

    The model is y(x) = beta t(x) + Z(x), where Z is a zero-mean Gaussian process
    with variance sigma^2 and Gaussian correlation. With t(x) = 1 this is ordinary
    kriging; with t(x) a low-fidelity predictor it is hierarchical kriging and
    beta is the scaling factor beta_0. The correlation parameter theta is chosen
    by maximizing the concentrated log-likelihood unless it is given.
    """

    def __init__(self, x, y, trend=None, theta=None, nugget=NUGGET):
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.trend = trend if trend is not None else np.ones_like
        self.nugget = nugget
        self.t = self.trend(self.x)
        self.theta = self.fit_theta() if theta is None else float(theta)
        self._factorize(self.theta)

    def _factorize(self, theta):
        """Compute beta, sigma^2 and the solves needed by the predictor."""
        n = len(self.x)
        corr = gaussian_correlation(self.x, self.x, theta) + self.nugget * np.eye(n)
        chol = np.linalg.cholesky(corr)
        solve = lambda b: np.linalg.solve(chol.T, np.linalg.solve(chol, b))  # noqa: E731
        self.r_inv_t = solve(self.t)
        self.t_r_t = self.t @ self.r_inv_t
        self.beta = (self.r_inv_t @ self.y) / self.t_r_t
        self.residual_weights = solve(self.y - self.beta * self.t)
        self.sigma2 = (self.y - self.beta * self.t) @ self.residual_weights / n
        self.log_det = 2.0 * np.sum(np.log(np.diag(chol)))
        self.chol = chol

    def concentrated_log_likelihood(self, theta):
        """ln L(theta) = -(n/2) ln sigma^2(theta) - (1/2) ln det R(theta)."""
        try:
            self._factorize(theta)
        except np.linalg.LinAlgError:
            return -np.inf
        n = len(self.x)
        return -0.5 * n * np.log(max(self.sigma2, 1e-300)) - 0.5 * self.log_det

    def fit_theta(self):
        """Grid search in log10(theta), then a bounded 1D refinement."""
        grid = np.linspace(*LOG10_THETA_BOUNDS, 41)
        values = [self.concentrated_log_likelihood(10.0**g) for g in grid]
        k = int(np.argmax(values))
        lo = grid[max(k - 1, 0)]
        hi = grid[min(k + 1, len(grid) - 1)]
        result = minimize_scalar(
            lambda g: -self.concentrated_log_likelihood(10.0**g),
            bounds=(lo, hi),
            method="bounded",
        )
        best = result.x if -result.fun >= values[k] else grid[k]
        return 10.0**best

    def predict(self, x_new, return_mse=False):
        """Kriging predictor beta t(x) + r(x)^T R^-1 (y - beta t) and its MSE."""
        x_new = np.asarray(x_new, dtype=float)
        r = gaussian_correlation(x_new, self.x, self.theta)
        t_new = self.trend(x_new)
        y_hat = self.beta * t_new + r @ self.residual_weights
        if not return_mse:
            return y_hat
        r_inv_r = np.linalg.solve(self.chol.T, np.linalg.solve(self.chol, r.T))
        u = self.r_inv_t @ r.T - t_new
        mse = self.sigma2 * (1.0 - np.sum(r.T * r_inv_r, axis=0) + u**2 / self.t_r_t)
        return y_hat, np.maximum(mse, 0.0)


def fit_models(x_lf, x_hf):
    """Return (HF-only ordinary kriging, LF kriging, hierarchical kriging)."""
    hf_only = Kriging(x_hf, f_high(x_hf))
    lf_model = Kriging(x_lf, f_low(x_lf))
    hk = Kriging(x_hf, f_high(x_hf), trend=lf_model.predict)
    return hf_only, lf_model, hk


def rmse(model, x_test):
    return np.sqrt(np.mean((model.predict(x_test) - f_high(x_test)) ** 2))


def latin_hypercube_1d(n, rng):
    """One random point in each of n equal intervals of [0, 1]."""
    return np.sort((rng.permutation(n) + rng.uniform(size=n)) / n)


def rmse_study(x_lf, x_test, seed=SEED, low=f_low, theta=None):
    """Quartiles of the test RMSE of both models over random designs.

    A given theta is used for the hierarchical model instead of the fitted one.
    """
    rng = np.random.default_rng(seed)
    lf_model = Kriging(x_lf, low(x_lf))
    results = {"kriging": [], "hk": []}
    for n_hf in N_HF_RANGE:
        errs = {"kriging": [], "hk": []}
        for _ in range(N_SEEDS):
            x_hf = latin_hypercube_1d(n_hf, rng)
            errs["kriging"].append(rmse(Kriging(x_hf, f_high(x_hf)), x_test))
            hk = Kriging(x_hf, f_high(x_hf), trend=lf_model.predict, theta=theta)
            errs["hk"].append(rmse(hk, x_test))
        for key, values in errs.items():
            results[key].append(np.percentile(values, [25, 50, 75]))
    return {key: np.array(value) for key, value in results.items()}


def plot_prediction(ax, model, x_plot, x_hf, title, low=f_low, x_lf=None):
    """Truth, cheap model, prediction with band and samples in one panel."""
    y_hat, mse = model.predict(x_plot, return_mse=True)
    band = 2.0 * np.sqrt(mse)
    color = C.orange if x_lf is None else C.blue
    ax.fill_between(x_plot, y_hat - band, y_hat + band, color=color, alpha=0.18, lw=0)
    ax.plot(x_plot, f_high(x_plot), color=C.ink, lw=2, label="expensive model")
    ax.plot(x_plot, y_hat, color=color, ls="--", label=r"prediction $\pm 2\hat{s}$")
    if x_lf is not None:
        ax.plot(x_plot, low(x_plot), color=C.aqua, lw=1.5, label="cheap model")
        ax.plot(x_lf, low(x_lf), "o", color=C.aqua, mfc="white", ms=6)
    ax.plot(x_hf, f_high(x_hf), "o", color=C.ink, ms=8, zorder=5)
    ax.set(ylim=(-12, 25), xlabel="$x$", ylabel="$y$", title=title)
    ax.legend(loc="upper left", fontsize=10)


def plot_medians(ax, curves):
    """Median error with quartile band for each (study rows, colour, label)."""
    n_hf = np.array(list(N_HF_RANGE))
    for q, color, label in curves:
        ax.fill_between(n_hf, q[:, 0], q[:, 2], color=color, alpha=0.15, lw=0)
        ax.semilogy(n_hf, q[:, 1], "o-", color=color, ms=5, label=label)
    ax.set(xlabel="number of expensive samples", ylabel="RMS error", ylim=(0.02, 100))
    ax.legend(loc="upper right", fontsize=10)


def make_figure(x_lf, x_hf, x_test, study):
    """Expensive samples alone, both fidelities, and the error against samples."""
    hf_only, _, hk = fit_models(x_lf, x_hf)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.8))
    plot_prediction(axs[0], hf_only, x_test, x_hf,
                    f"4 expensive samples: error {rmse(hf_only, x_test):.2f}")  # fmt: skip
    plot_prediction(axs[1], hk, x_test, x_hf,
                    f"With 11 cheap ones: error {rmse(hk, x_test):.2f}", x_lf=x_lf)  # fmt: skip
    plot_medians(
        axs[2],
        (
            (study["kriging"], C.orange, "expensive samples only"),
            (study["hk"], C.blue, "hierarchical kriging"),
        ),
    )
    axs[2].set_title(f"Median of {N_SEEDS} random designs")
    fig.tight_layout()
    return fig


def plot_misleading(x_lf, x_test, study, misled):
    """The same method with a cheap model whose valley is in the wrong place."""
    x_hf = X_HF_CLASSIC
    lf_model = Kriging(x_lf, f_shifted(x_lf))
    hk = Kriging(x_hf, f_high(x_hf), trend=lf_model.predict)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    plot_prediction(axs[0], hk, x_test, x_hf,
                    f"Valley in the wrong place: error {rmse(hk, x_test):.2f}",
                    low=f_shifted, x_lf=x_lf)  # fmt: skip
    plot_medians(
        axs[1],
        (
            (misled["hk"], C.red, "misleading cheap model"),
            (study["kriging"], C.orange, "no cheap model"),
            (study["hk"], C.blue, "good cheap model"),
        ),
    )
    axs[1].set_title("A misleading model gains nothing")
    fig.tight_layout()
    return fig, hk


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    use_note_style()
    x_lf = np.linspace(0.0, 1.0, N_LF)
    x_test = np.linspace(0.0, 1.0, N_TEST)

    hf_only, lf_model, hk = fit_models(x_lf, X_HF_CLASSIC)
    lf_rmse = np.sqrt(np.mean((lf_model.predict(x_test) - f_low(x_test)) ** 2))
    print(f"LF kriging:   theta = {lf_model.theta:8.2f}, RMSE vs f_l = {lf_rmse:.3f}")
    print(
        f"HF kriging:   theta = {hf_only.theta:8.2f}, "
        f"RMSE = {rmse(hf_only, x_test):.3f}"
    )
    print(
        f"HK:           theta = {hk.theta:8.2f}, beta_0 = {hk.beta:.3f}, "
        f"RMSE = {rmse(hk, x_test):.3f}"
    )

    study = rmse_study(x_lf, x_test)
    print("n_HF  median RMSE kriging  median RMSE HK")
    for n, q_k, q_h in zip(N_HF_RANGE, study["kriging"], study["hk"]):
        print(f"{n:4d}  {q_k[1]:19.3f}  {q_h[1]:14.4f}")

    fixed = rmse_study(x_lf, x_test, theta=FIXED_THETA)
    print(f"3 HF samples, theta fixed at {FIXED_THETA}: HK {fixed['hk'][0][1]:.3f}")
    misled = rmse_study(x_lf, x_test, low=f_shifted)
    correlation = np.corrcoef(f_shifted(x_test), f_high(x_test))[0, 1]
    print(f"misleading LF model, r^2 = {correlation**2:.2f}:")
    for n, q_h in zip(N_HF_RANGE, misled["hk"]):
        print(f"{n:4d}  {q_h[1]:14.3f}")

    misleading, hk = plot_misleading(x_lf, x_test, study, misled)
    print(f"classic design: beta_0 = {hk.beta:.3f}, RMSE = {rmse(hk, x_test):.3f}")
    finish_figures(
        {
            "hierarchical_kriging_multifidelity.png": make_figure(
                x_lf, X_HF_CLASSIC, x_test, study
            ),
            "misleading_low_fidelity.png": misleading,
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
