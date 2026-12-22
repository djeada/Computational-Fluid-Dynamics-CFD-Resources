"""Show the bias-variance trade-off with polynomial fits of increasing degree.

Twenty noisy samples of a smooth response y(x) at fixed, equally spaced
locations are fitted by least-squares Legendre polynomials of degree 0 to 15.
Panel 1 shows an underfit, a well-chosen and an overfit model; panel 2 the
training, validation and leave-one-out cross-validation error against degree;
panel 3 a Monte Carlo estimate of squared bias, variance and noise over many
independent noise realisations of the training set. A second figure shows two
ways to fool oneself: a random split of related cases, and picking the best of
many models on a small validation set.
"""

import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import legendre

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 1
N_TRAIN = 20  # training samples per data set
N_VALIDATION = 500  # independent validation samples
NOISE_STD = 0.2  # standard deviation of the observation noise
MAX_DEGREE = 15  # highest polynomial degree tried
SHOWN_DEGREES = (1, 7, 15)  # degrees drawn in panel 1
N_FOLDS = N_TRAIN  # folds in k-fold cross-validation (N_TRAIN = leave-one-out)
N_DATASETS = 400  # training sets in the Monte Carlo bias-variance estimate
N_TEST = 200  # test locations for the bias-variance estimate

CAR_COUNTS = (10, 20, 40, 80, 160)  # sizes of the synthetic car data sets
N_SHAPE = 6  # shape parameters of a car, each scaled to [0, 1]
YAW = np.linspace(0.0, 1.0, 5)  # yaw angles run for every car, scaled to [0, 1]
CAR_REPEATS = 20  # independent data sets per size
SELECTION_SIZES = (10, 40, 160)  # validation points of the selection experiment
SELECTION_MODELS = (1, 2, 5, 10, 20, 50, 100, 200, 500)  # models tried


def true_function(x):
    """Smooth response on x in [0, 1]: one dominant wave plus a weaker one."""
    return np.sin(2.0 * np.pi * x) + 0.3 * np.cos(5.0 * np.pi * x)


def training_locations(n=None):
    """Fixed, equally spaced design points (cell centres of n bins on [0, 1])."""
    n = N_TRAIN if n is None else n
    return (np.arange(n) + 0.5) / n


def sample_data(x, rng, noise_std=NOISE_STD):
    """Noisy observations y = f(x) + eps, eps ~ N(0, noise_std^2)."""
    return true_function(x) + noise_std * rng.standard_normal(x.size)


def fit_polynomial(x, y, degree):
    """Least-squares Legendre coefficients in the variable 2x - 1.

    High degrees on few points are ill-conditioned on purpose (that is the
    overfitting regime), so numpy's RankWarning is silenced.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", np.exceptions.RankWarning)
        return legendre.legfit(2.0 * x - 1.0, y, degree)


def predict(coeffs, x):
    return legendre.legval(2.0 * x - 1.0, coeffs)


def rmse(prediction, target):
    return float(np.sqrt(np.mean((prediction - target) ** 2)))


def kfold_indices(n, k, rng):
    """Shuffle 0..n-1 and split into k nearly equal folds."""
    return np.array_split(rng.permutation(n), k)


def kfold_cv(x, y, degree, k, rng):
    """Pooled k-fold cross-validation RMSE.

    Every sample is predicted once by the model trained on the other k - 1
    folds; the RMSE of those held-out predictions is returned. k = len(x)
    gives leave-one-out cross-validation.
    """
    held_out = np.empty_like(y)
    for fold in kfold_indices(len(x), k, rng):
        train = np.setdiff1d(np.arange(len(x)), fold)
        held_out[fold] = predict(fit_polynomial(x[train], y[train], degree), x[fold])
    return rmse(held_out, y)


def bias_variance(degree, rng, n_datasets=N_DATASETS, x_test=None):
    """Monte Carlo bias^2 and variance of a degree-d fit, averaged over x_test.

    The design points are fixed; only the noise changes between training sets.
    Each of n_datasets training sets gives a prediction f_hat_j(x). With
    f_bar = mean_j f_hat_j, bias^2 = mean_x (f_bar - f)^2 and
    variance = mean_x mean_j (f_hat_j - f_bar)^2.
    """
    if x_test is None:
        x_test = np.linspace(training_locations()[0], training_locations()[-1], N_TEST)
    predictions = np.empty((n_datasets, x_test.size))
    x = training_locations()
    for j in range(n_datasets):
        y = sample_data(x, rng)
        predictions[j] = predict(fit_polynomial(x, y, degree), x_test)
    mean_prediction = predictions.mean(axis=0)
    bias2 = float(np.mean((mean_prediction - true_function(x_test)) ** 2))
    variance = float(np.mean(predictions.var(axis=0)))
    return bias2, variance, predictions


def compute_curves(seed=SEED):
    """All errors needed for panels 2 and 3."""
    rng = np.random.default_rng(seed)
    x = training_locations()
    y = sample_data(x, rng)
    x_val = rng.uniform(x[0], x[-1], N_VALIDATION)
    y_val = sample_data(x_val, rng)
    degrees = np.arange(MAX_DEGREE + 1)
    train_err, val_err, cv_err, bias2, variance = ([] for _ in range(5))
    for degree in degrees:
        coeffs = fit_polynomial(x, y, degree)
        train_err.append(rmse(predict(coeffs, x), y))
        val_err.append(rmse(predict(coeffs, x_val), y_val))
        cv_err.append(kfold_cv(x, y, degree, N_FOLDS, rng))
        b2, var, _ = bias_variance(degree, rng)
        bias2.append(b2)
        variance.append(var)
    return {
        "data": (x, y),
        "degrees": degrees,
        "train": np.array(train_err),
        "val": np.array(val_err),
        "cv": np.array(cv_err),
        "bias2": np.array(bias2),
        "variance": np.array(variance),
    }


def car_drag(shape, yaw):
    """Invented drag of a car [counts]: a bumpy function of shape plus a yaw trend."""
    phase = np.pi * shape @ np.array([0.9, 0.7, 0.5, 0.8, 0.4, 0.6])
    offset = 12.0 * np.sin(phase) + 15.0 * (shape[:, 0] - shape[:, 1])
    return offset + 25.0 * yaw**2


def car_dataset(n_cars, rng):
    """Every car at every yaw angle: inputs, drag with 1 count of noise, car number."""
    shape = np.repeat(rng.random((n_cars, N_SHAPE)), YAW.size, axis=0)
    yaw = np.tile(YAW, n_cars)
    drag = car_drag(shape, yaw) + rng.standard_normal(yaw.size)
    return np.column_stack([shape, yaw]), drag, np.repeat(np.arange(n_cars), YAW.size)


def smooth_predictor(x, y, x_new, length=0.6, nugget=1e-2):
    """Gaussian-process mean with fixed length scale and nugget."""

    def kernel(a, b):
        return np.exp(-0.5 * ((a[:, None] - b) ** 2).sum(-1) / length**2)

    weights = np.linalg.solve(kernel(x, x) + nugget * np.eye(len(y)), y - y.mean())
    return y.mean() + kernel(x_new, x) @ weights


def split_errors(n_cars, rng):
    """RMSE [counts] by random 5-fold CV, by CV over whole cars, and on new cars."""
    x, y, car = car_dataset(n_cars, rng)
    fold_random = rng.permutation(len(y)) % 5
    fold_group = rng.permutation(n_cars)[car] % 5
    errors = []
    for fold in (fold_random, fold_group):
        held_out = np.empty_like(y)
        for k in range(5):
            test = fold == k
            held_out[test] = smooth_predictor(x[~test], y[~test], x[test])
        errors.append(rmse(held_out, y))
    x_new, y_new, _ = car_dataset(200, rng)
    errors.append(rmse(smooth_predictor(x, y, x_new), y_new))
    return errors


def leakage_study(counts=CAR_COUNTS, repeats=CAR_REPEATS, seed=SEED):
    """Mean of split_errors over independent data sets; rows follow `counts`."""
    rows = []
    for n in counts:
        rng = np.random.default_rng([seed, n])
        rows.append(np.mean([split_errors(n, rng) for _ in range(repeats)], axis=0))
    return np.array(rows)


def winner_error(n_models, n_validation, rng, repeats=2000):
    """Mean validation RMSE of the best of many equally bad models.

    Every model has independent errors of standard deviation one, so the true RMSE
    of the winner is one whatever its validation score says.
    """
    chi2 = rng.chisquare(n_validation, (repeats, n_models))
    return float(np.mean(np.sqrt(chi2.min(axis=1) / n_validation)))


def make_figure(curves):
    x, y = curves["data"]
    degrees = curves["degrees"]
    fine = np.linspace(0.0, 1.0, 400)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6))

    ax = axes[0]
    ax.plot(x, y, "o", color=C.gray, ms=5, label=f"{N_TRAIN} samples")
    for degree, color in zip(SHOWN_DEGREES, (C.violet, C.orange, C.red)):
        curve = predict(fit_polynomial(x, y, degree), fine)
        ax.plot(fine, curve, color=color, lw=1.8, label=f"degree {degree}")
    ax.plot(fine, true_function(fine), color=C.ink, lw=1.2, label="truth")
    ax.set(xlabel="input x", ylabel="response y", ylim=(-2.0, 2.4))
    ax.set_xticks((0, 0.5, 1))
    ax.set_title("Too stiff, about right, too free")
    ax.legend(fontsize=10, loc="upper right", ncol=2)

    ax = axes[1]
    for key, label, color, marker in (
        ("train", "training", C.blue, "o"),
        ("val", "500 new points", C.orange, "s"),
        ("cv", "leave-one-out", C.aqua, "^"),
    ):
        ax.semilogy(degrees, curves[key], marker=marker, ms=5, color=color, label=label)
    ax.axhline(NOISE_STD, color=C.gray, ls="--", lw=1.2)
    ax.text(0, 0.82 * NOISE_STD, "noise", color=C.gray, size=10, va="top")
    ax.set(xlabel="degree of the polynomial", ylabel="RMS error", ylim=(0.03, 50))
    ax.set_title("The training error only falls")
    ax.legend(fontsize=10, loc="upper left")

    ax = axes[2]
    total = curves["bias2"] + curves["variance"] + NOISE_STD**2
    ax.semilogy(degrees, total, color=C.ink, label="expected error, sum of all")
    ax.semilogy(degrees, curves["bias2"], "o-", ms=5, color=C.violet, label="bias$^2$")
    ax.semilogy(degrees, curves["variance"], "s-", ms=5, color=C.red, label="variance")
    ax.axhline(NOISE_STD**2, color=C.gray, ls="--", lw=1.2, label="noise")
    ax.set(xlabel="degree of the polynomial", ylabel="mean squared error")
    ax.set_ylim(2e-5, 20)
    ax.set_title("Bias falls, variance rises")
    ax.legend(fontsize=10, loc="upper right", ncol=2)
    fig.tight_layout()
    return fig


def plot_self_deception(leakage):
    """Random splits of related cases, and the best of many models."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    names = ("random split", "split by car", "really new cars")
    styles = zip(leakage.T, names, (C.red, C.blue, C.ink), ("s-", "o-", "x--"))
    for values, name, color, style in styles:
        left.semilogx(CAR_COUNTS, values, style, color=color, label=name)
    left.set_xticks(CAR_COUNTS, [str(n) for n in CAR_COUNTS])
    left.minorticks_off()
    left.set(xlabel="cars in the data set, five yaw angles each")
    left.set(ylabel="RMS error [drag counts]", ylim=(0, None))
    left.set_title("Siblings in the training set flatter")
    left.legend(fontsize=10)

    rng = np.random.default_rng(SEED)
    for n, color in zip(SELECTION_SIZES, (C.red, C.violet, C.aqua)):
        scores = [winner_error(m, n, rng) for m in SELECTION_MODELS]
        label = f"{n} validation points"
        right.semilogx(SELECTION_MODELS, scores, "o-", ms=5, color=color, label=label)
    right.axhline(1.0, color=C.ink, ls="--", lw=1.2)
    right.text(500, 1.02, "true error of every model", ha="right", size=10)
    right.set(xlabel="number of models tried", ylabel="validation error of the best")
    right.set_ylim(0, 1.15)
    right.set_title("The best of many looks better than it is")
    right.legend(fontsize=10, loc="lower left")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    curves = compute_curves()
    for d in curves["degrees"]:
        print(
            f"d={d:2d}  train={curves['train'][d]:.3f}  val={curves['val'][d]:.3f}  "
            f"cv={curves['cv'][d]:.3f}  bias2={curves['bias2'][d]:.4f}  "
            f"var={curves['variance'][d]:.4f}"
        )
    leakage = leakage_study()
    print("\ncars  random split  split by car  new cars   [drag counts]")
    for n, row in zip(CAR_COUNTS, leakage):
        print(f"{n:4d}  {row[0]:12.2f}  {row[1]:12.2f}  {row[2]:8.2f}")

    figures = {
        "bias_variance_tradeoff.png": make_figure(curves),
        "misleading_validation.png": plot_self_deception(leakage),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
