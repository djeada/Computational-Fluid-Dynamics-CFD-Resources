"""Illustrate regression, classification and clustering on synthetic flow data.

The first figure has three panels, each computed in numpy:
1. supervised regression: a Gaussian-process fit to noisy drag coefficients
   versus rear slant angle, with its 95 % predictive band;
2. supervised classification: logistic regression separating laminar from
   turbulent boundary-layer samples in the (log10 Re_x, Tu) plane;
3. unsupervised clustering: k-means on unlabelled wake features
   (mean drag, RMS lift) that come from three flow regimes.
The second figure asks three regression models about angles beyond their data, and
the third compares the cost of a surrogate with that of direct simulation.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 3

# Regression: drag coefficient versus rear slant angle.
N_REGRESSION = 25  # number of noisy CFD-like samples
SLANT_MIN, SLANT_MAX = 0.0, 40.0  # rear slant angle range, degrees
CD_NOISE_STD = 0.008  # standard deviation of the Cd scatter
GP_LENGTH = 6.0  # Gaussian-process correlation length, degrees
GP_SIGNAL_STD = 0.03  # Gaussian-process prior standard deviation of Cd
Z_95 = 1.96  # two-sided 95 % normal quantile

# Classification: laminar or turbulent boundary layer.
N_CLASSIFICATION = 200  # labelled samples
LOG_RE_MIN, LOG_RE_MAX = 5.0, 6.5  # log10 of the local Reynolds number Re_x
TU_MIN, TU_MAX = 0.0, 3.0  # free-stream turbulence intensity, percent
LOG_RE_CRIT_0 = 6.2  # transition log10 Re_x at Tu = 0 (synthetic rule)
LOG_RE_CRIT_SLOPE = -0.35  # change of transition log10 Re_x per percent Tu
LABEL_SHARPNESS = 8.0  # sharpness of the label probability around the rule
LOGISTIC_ITERATIONS = 25  # Newton (IRLS) iterations

# Clustering: three wake regimes.
REGIME_CENTRES = np.array([[1.05, 0.02], [1.35, 0.30], [1.20, 0.12]])  # (Cd, CL')
REGIME_SPREADS = np.array([[0.04, 0.012], [0.06, 0.04], [0.05, 0.025]])
N_PER_REGIME = 60  # samples per regime
N_CLUSTERS = 3  # k in k-means
KMEANS_ITERATIONS = 50  # maximum Lloyd iterations

SLANT_KNOWN = 25.0  # largest slant angle in the data of the second figure, degrees

COST_CFD = 500.0  # core-hours of one simulation in the cost example
N_DATA_RUNS = 220  # simulations for training and testing the surrogate
COST_TRAINING = 100.0  # core-hours to fit the surrogate


def drag_coefficient(slant_deg):
    """Smooth synthetic Cd(phi): a drag rise towards 30 degrees, then a drop."""
    phi = np.asarray(slant_deg, dtype=float)
    return 0.25 + 0.06 * np.exp(-(((phi - 30.0) / 7.0) ** 2)) + 0.0008 * phi


def rbf_kernel(a, b, length=GP_LENGTH, signal_std=GP_SIGNAL_STD):
    """Squared-exponential covariance k(a, b) = s^2 exp(-(a - b)^2 / (2 l^2))."""
    return signal_std**2 * np.exp(-0.5 * ((a[:, None] - b[None, :]) / length) ** 2)


def gp_regression(x, y, x_new, noise_std=CD_NOISE_STD):
    """Gaussian-process posterior mean and 95 % predictive half-width.

    A constant prior mean equal to the sample mean is removed first. The
    predictive variance includes the observation noise.
    """
    y_mean = y.mean()
    gram = rbf_kernel(x, x) + noise_std**2 * np.eye(len(x))
    cross = rbf_kernel(x_new, x)
    chol = np.linalg.cholesky(gram)
    alpha = np.linalg.solve(chol.T, np.linalg.solve(chol, y - y_mean))
    v = np.linalg.solve(chol, cross.T)
    mean = y_mean + cross @ alpha
    var = GP_SIGNAL_STD**2 - np.sum(v**2, axis=0) + noise_std**2
    return mean, Z_95 * np.sqrt(var)


def make_classification_data(rng):
    """Samples in (log10 Re_x, Tu) labelled 1 (turbulent) or 0 (laminar)."""
    log_re = rng.uniform(LOG_RE_MIN, LOG_RE_MAX, N_CLASSIFICATION)
    tu = rng.uniform(TU_MIN, TU_MAX, N_CLASSIFICATION)
    margin = log_re - (LOG_RE_CRIT_0 + LOG_RE_CRIT_SLOPE * tu)
    probability = 1.0 / (1.0 + np.exp(-LABEL_SHARPNESS * margin))
    labels = (rng.random(N_CLASSIFICATION) < probability).astype(float)
    return np.column_stack([log_re, tu]), labels


def fit_logistic_regression(features, labels, iterations=LOGISTIC_ITERATIONS):
    """Logistic regression by Newton's method (iteratively reweighted least squares).

    Minimises the cross-entropy -sum[y log s + (1 - y) log(1 - s)] with
    s = sigmoid(w^T x + b). A tiny ridge term keeps the Hessian invertible.
    Returns (w, b) in the original, unscaled feature units.
    """
    mean, std = features.mean(axis=0), features.std(axis=0)
    x = np.column_stack([(features - mean) / std, np.ones(len(features))])
    theta = np.zeros(x.shape[1])
    for _ in range(iterations):
        s = 1.0 / (1.0 + np.exp(-x @ theta))
        gradient = x.T @ (s - labels) + 1e-6 * theta
        hessian = (x * (s * (1.0 - s))[:, None]).T @ x + 1e-6 * np.eye(x.shape[1])
        theta -= np.linalg.solve(hessian, gradient)
    weights = theta[:-1] / std
    bias = theta[-1] - weights @ mean
    return weights, bias


def make_clustering_data(rng):
    """Unlabelled wake features drawn from three Gaussian regimes."""
    blobs = [
        centre + spread * rng.standard_normal((N_PER_REGIME, 2))
        for centre, spread in zip(REGIME_CENTRES, REGIME_SPREADS)
    ]
    return np.vstack(blobs)


def kmeans(points, k, rng, iterations=KMEANS_ITERATIONS):
    """Lloyd's k-means with k-means++ initialisation on standardised features.

    Returns labels, centroids (in the original units) and the within-cluster
    sum of squares in standardised units.
    """
    mean, std = points.mean(axis=0), points.std(axis=0)
    z = (points - mean) / std
    centroids = [z[rng.integers(len(z))]]
    for _ in range(1, k):
        d2 = np.min([np.sum((z - c) ** 2, axis=1) for c in centroids], axis=0)
        centroids.append(z[rng.choice(len(z), p=d2 / d2.sum())])
    centroids = np.array(centroids)
    labels = np.zeros(len(z), dtype=int)
    for iteration in range(iterations):
        distances = np.sum((z[:, None, :] - centroids[None]) ** 2, axis=2)
        new_labels = distances.argmin(axis=1)
        if iteration > 0 and np.array_equal(new_labels, labels):
            break
        labels = new_labels
        centroids = np.array([z[labels == j].mean(axis=0) for j in range(k)])
    inertia = float(np.sum((z - centroids[labels]) ** 2))
    return labels, centroids * std + mean, inertia


def break_even(cost_cfd=COST_CFD, n_data=N_DATA_RUNS, training=COST_TRAINING):
    """Number of queries at which a surrogate has cost as much as direct runs."""
    return (n_data * cost_cfd + training) / cost_cfd


def plot_regression(ax, rng):
    slant = np.sort(rng.uniform(SLANT_MIN, SLANT_MAX, N_REGRESSION))
    cd = drag_coefficient(slant) + CD_NOISE_STD * rng.standard_normal(N_REGRESSION)
    fine = np.linspace(SLANT_MIN, SLANT_MAX, 300)
    mean, half = gp_regression(slant, cd, fine)
    ax.fill_between(fine, mean - half, mean + half, color=C.orange, alpha=0.18, lw=0)
    ax.plot(fine, drag_coefficient(fine), color=C.ink, lw=1.2, label="truth")
    ax.plot(fine, mean, color=C.orange, label="prediction, 95% band")
    ax.plot(slant, cd, "o", color=C.gray, ms=5, label="samples")
    ax.set(xlabel=r"rear slant angle [$^\circ$]", ylabel="drag coefficient")
    ax.set_title("Regression: predict a number")
    ax.legend(fontsize=10, loc="upper left")


def plot_classification(ax, rng):
    features, labels = make_classification_data(rng)
    weights, bias = fit_logistic_regression(features, labels)
    for value, marker, color, name in (
        (0.0, "o", C.blue, "laminar"),
        (1.0, "^", C.red, "turbulent"),
    ):
        chosen = features[labels == value]
        ax.plot(*chosen.T, marker, color=color, ms=4.5, label=name)
    tu = np.array([TU_MIN, TU_MAX])
    ax.plot(-(weights[1] * tu + bias) / weights[0], tu, color=C.orange, label="learned")
    ax.plot(LOG_RE_CRIT_0 + LOG_RE_CRIT_SLOPE * tu, tu, "--", color=C.ink, lw=1.2)
    ax.lines[-1].set_label("true rule")
    accuracy = np.mean(((features @ weights + bias) > 0) == (labels == 1))
    ax.set(xlabel=r"$\log_{10} Re_x$", ylabel="free-stream turbulence [%]")
    ax.set(xlim=(LOG_RE_MIN, LOG_RE_MAX), ylim=(TU_MIN, 1.35 * TU_MAX))
    ax.set_title("Classification: predict a label")
    ax.legend(fontsize=10, loc="upper center", ncol=2)
    return accuracy


def plot_clustering(ax, rng):
    points = make_clustering_data(rng)
    labels, centroids, _ = kmeans(points, N_CLUSTERS, rng)
    for j, (color, marker) in enumerate(zip((C.blue, C.aqua, C.violet), "osD")):
        ax.plot(*points[labels == j].T, marker, color=color, ms=4.5)
    ax.plot(*centroids.T, "X", color=C.orange, mec="white", ms=14, label="group means")
    ax.set(xlabel="mean drag coefficient", ylabel="RMS lift coefficient")
    ax.set_title("Clustering: find groups")
    ax.legend(fontsize=10, loc="upper left")


def make_figure(seed=SEED):
    rng = np.random.default_rng(seed)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6))
    plot_regression(axes[0], rng)
    plot_classification(axes[1], rng)
    plot_clustering(axes[2], rng)
    fig.tight_layout()
    return fig


def extrapolation_models(seed=SEED):
    """Fit three models to samples below SLANT_KNOWN and evaluate them up to 40 deg."""
    rng = np.random.default_rng(seed)
    slant = np.linspace(SLANT_MIN, SLANT_KNOWN, N_REGRESSION)
    cd = drag_coefficient(slant) + CD_NOISE_STD * rng.standard_normal(N_REGRESSION)
    fine = np.linspace(SLANT_MIN, SLANT_MAX, 401)
    mean, half = gp_regression(slant, cd, fine)
    line, quadratic = (np.polyval(np.polyfit(slant, cd, d), fine) for d in (1, 2))
    return {
        "samples": (slant, cd),
        "angle": fine,
        "line": line,
        "quadratic": quadratic,
        "gaussian process": mean,
        "half width": half,
    }


def plot_extrapolation(models):
    """Models that agree on the data and disagree beyond it."""
    fine = models["angle"]
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    ax.axvspan(SLANT_MIN, SLANT_KNOWN, color="#f3f3f3", lw=0)
    mean, half = models["gaussian process"], models["half width"]
    ax.fill_between(fine, mean - half, mean + half, color=C.orange, alpha=0.18, lw=0)
    ax.plot(fine, mean, color=C.orange, label="Gaussian process, 95% band")
    ax.plot(fine, models["line"], color=C.aqua, label="line")
    ax.plot(fine, models["quadratic"], color=C.violet, label="quadratic")
    ax.plot(fine, drag_coefficient(fine), color=C.ink, lw=1.4, label="truth")
    ax.plot(*models["samples"], "o", color=C.gray, ms=5)
    ax.text(12.5, 0.213, "samples only here", color=C.gray, size=11, ha="center")
    ax.set(xlabel=r"rear slant angle [$^\circ$]", ylabel="drag coefficient")
    ax.set(xlim=(SLANT_MIN, SLANT_MAX), ylim=(0.205, 0.43))
    ax.set_title("The data end before the drag falls")
    ax.legend(fontsize=11, loc="upper left")
    fig.tight_layout()
    return fig


def plot_break_even():
    """Total cost of both routes against the number of queries."""
    queries = np.logspace(0, 4, 200)
    fixed = N_DATA_RUNS * COST_CFD + COST_TRAINING
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.loglog(queries, queries * COST_CFD, color=C.blue, label="simulate every query")
    ax.loglog(queries, np.full(200, fixed), color=C.orange, label="build a surrogate")
    ax.axvline(break_even(), color=C.gray, ls=":", lw=1.3)
    ax.text(1.12 * break_even(), 900, f"{break_even():.0f} queries", color=C.gray)
    ax.set(xlabel="number of designs to evaluate", ylabel="core-hours")
    ax.set_title("A surrogate is paid for in advance")
    ax.legend(fontsize=11, loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    models = extrapolation_models()
    truth = drag_coefficient(models["angle"])
    inside = models["angle"] <= SLANT_KNOWN
    print("RMS error in Cd     inside the data   beyond it")
    for name in ("line", "quadratic", "gaussian process"):
        error = models[name] - truth
        rms = [np.sqrt(np.mean(error[part] ** 2)) for part in (inside, ~inside)]
        print(f"{name:18s} {rms[0]:12.4f} {rms[1]:14.4f}")
    print(f"break-even after {break_even():.1f} queries")

    figures = {
        "ml_learning_paradigms.png": make_figure(),
        "learning_beyond_the_data.png": plot_extrapolation(models),
        "surrogate_break_even.png": plot_break_even(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
