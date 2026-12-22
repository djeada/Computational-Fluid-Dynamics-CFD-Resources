"""Show three ways in which a dataset gives a wrong impression of a drag model.

A synthetic drag function with eight shape parameters and a yaw angle is sampled
like a CFD campaign. The same model is tested with rows drawn at random and with
whole designs held out, trained with more and more noisy labels, and trained
after the simulations with the highest drag have been lost.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 6
N_PARAMETERS = 8  # shape parameters, each scaled to [-1, 1]
N_DESIGNS = 60  # designs in the yaw campaign
YAW = np.linspace(0, 10, 11)  # yaw angles simulated for each design [deg]
N_SPLITS = 20  # repetitions of every split
LABEL_NOISE = 2.0  # standard deviation of the label error [counts]
TRAIN_SIZES = np.array([25, 50, 100, 200, 400, 800, 1600])
N_TEST = 2000  # new designs used as the reference test set
LENGTH = 3.0  # Gaussian-kernel length for shape parameters [-]
YAW_LENGTH = 1.0  # kernel length for the yaw angle, scaled to [0, 1]
LOST_FRACTION = 0.2  # share of the designs, those of highest drag, whose runs fail


def drag(shape, yaw=0.0):
    """Synthetic drag [counts] of designs with parameters in [-1, 1]."""
    p = np.asarray(shape, dtype=float).T
    base = 290 + 14 * p[0] - 10 * p[1] + 8 * p[2] ** 2 + 6 * p[3] * p[4]
    base = base + 9 * np.sin(2.0 * p[5]) + 5 * p[6] * p[0] - 4 * p[7]
    return base + (0.25 + 0.08 * p[1]) * np.asarray(yaw) ** 2


def kernel(a, b):
    """Gaussian kernel between rows; the last column is the scaled yaw angle."""
    lengths = np.r_[np.full(a.shape[1] - 1, LENGTH), YAW_LENGTH]
    a, b = a / lengths, b / lengths
    d2 = (a**2).sum(1)[:, None] + (b**2).sum(1) - 2 * a @ b.T
    return np.exp(-0.5 * np.maximum(d2, 0))


def fit_predict(x_train, y_train, x_test, ridge=1e-4):
    """Kernel ridge regression around the training mean."""
    mean = y_train.mean()
    gram = kernel(x_train, x_train) + ridge * np.eye(len(x_train))
    return mean + kernel(x_test, x_train) @ np.linalg.solve(gram, y_train - mean)


def rmse(a, b):
    return float(np.sqrt(np.mean((a - b) ** 2)))


def yaw_table(shapes):
    """One row per design and yaw angle: inputs, drag and design number."""
    design = np.repeat(np.arange(len(shapes)), YAW.size)
    yaw = np.tile(YAW, len(shapes))
    x = np.column_stack([shapes[design], yaw / YAW[-1]])
    return x, drag(shapes[design], yaw), design


def split_study(repeats=N_SPLITS, seed=SEED):
    """RMSE of random-row tests, held-out-design tests and new designs.

    Every split trains on 80% of the rows. Returns shape (repeats, 3).
    """
    rng = np.random.default_rng(seed)
    results = []
    for _ in range(repeats):
        x, y, design = yaw_table(rng.uniform(-1, 1, (N_DESIGNS, N_PARAMETERS)))
        x_new, y_new, _ = yaw_table(rng.uniform(-1, 1, (200, N_PARAMETERS)))
        rows = rng.random(len(y)).argsort() < 0.8 * len(y)
        designs = np.isin(design, rng.permutation(N_DESIGNS)[: round(0.8 * N_DESIGNS)])
        errors = [
            rmse(fit_predict(x[keep], y[keep], x[~keep]), y[~keep])
            for keep in (rows, designs)
        ]
        errors.append(rmse(fit_predict(x[designs], y[designs], x_new), y_new))
        results.append(errors)
    return np.array(results)


def shape_inputs(shapes):
    return np.column_stack([shapes, np.zeros(len(shapes))])


def learning_curve(sizes=TRAIN_SIZES, noise=LABEL_NOISE, repeats=5, seed=SEED + 1):
    """RMSE against noisy and against noise-free test labels for each size."""
    rng = np.random.default_rng(seed)
    test = rng.uniform(-1, 1, (N_TEST, N_PARAMETERS))
    clean = drag(test)
    noisy = clean + noise * rng.standard_normal(N_TEST)
    rows = []
    for n in sizes:
        errors = []
        for _ in range(repeats):
            shapes = rng.uniform(-1, 1, (n, N_PARAMETERS))
            y = drag(shapes) + noise * rng.standard_normal(n)
            # Ridge = noise variance / signal variance, the matching choice.
            guess = fit_predict(
                shape_inputs(shapes), y, shape_inputs(test), noise**2 / y.var()
            )
            errors.append([rmse(guess, noisy), rmse(guess, clean)])
        rows.append(np.mean(errors, axis=0))
    return np.array(rows)


def lost_runs_study(n=200, lost=LOST_FRACTION, seed=SEED + 2):
    """Predictions of a model trained without the designs of highest drag."""
    rng = np.random.default_rng(seed)
    shapes = rng.uniform(-1, 1, (n, N_PARAMETERS))
    y = drag(shapes)
    limit = np.quantile(y, 1 - lost)
    keep = y < limit
    test = rng.uniform(-1, 1, (N_TEST, N_PARAMETERS))
    truth = drag(test)
    predictions = [
        fit_predict(shape_inputs(shapes[k]), y[k], shape_inputs(test))
        for k in (np.ones(n, dtype=bool), keep)
    ]
    high = truth > limit
    summary = [
        (
            rmse(p[~high], truth[~high]),
            rmse(p[high], truth[high]),
            np.mean((p - truth)[high]),
        )
        for p in predictions
    ]
    return truth, predictions, limit, summary


def make_figure(splits, curve, lost):
    fig, axs = plt.subplots(1, 3, figsize=(14.5, 4.8), layout="constrained")
    ax = axs[0]
    means = splits.mean(axis=0)
    names = [
        "random rows\nheld out",
        "whole designs\nheld out",
        "in use, on\nnew designs",
    ]
    bars = ax.bar(names, means, 0.6, color=[C.red, C.blue, C.gray])
    ax.bar_label(bars, fmt="%.2f", padding=3)
    ax.set(
        ylabel="RMS error [counts]",
        title="Random rows flatter the model",
        ylim=(0, 1.2 * means.max()),
    )
    ax.grid(axis="x", visible=False)

    ax = axs[1]
    ax.loglog(TRAIN_SIZES, curve[:, 0], "o-", color=C.orange, label="noisy test labels")
    ax.loglog(TRAIN_SIZES, curve[:, 1], "o-", color=C.blue, label="exact test labels")
    ax.axhline(LABEL_NOISE, color=C.gray, ls=":")
    ax.text(TRAIN_SIZES[0], LABEL_NOISE * 0.93, "label noise", color=C.gray, va="top")
    ax.set(
        xlabel="training designs",
        ylabel="RMS error [counts]",
        title="Noisy test labels hide progress",
        ylim=(0.4, 20),
    )
    ax.set_xticks([25, 100, 400, 1600], ["25", "100", "400", "1600"])
    ax.set_yticks([0.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"])
    ax.minorticks_off()
    ax.legend(loc="upper right")

    truth, predictions, limit, _ = lost
    ax = axs[2]
    edges = np.quantile(truth, np.linspace(0, 1, 11))
    middle = 0.5 * (edges[1:] + edges[:-1])
    for guess, colour, name in (
        (predictions[1], C.red, "high-drag runs lost"),
        (predictions[0], C.blue, "all runs"),
    ):
        errors = [
            rmse(guess[k], truth[k])
            for k in (
                (truth >= low) & (truth <= high)
                for low, high in zip(edges[:-1], edges[1:])
            )
        ]
        ax.plot(middle, errors, "o-", color=colour, label=name)
    ax.axvline(limit, color=C.gray, ls=":")
    ax.set(
        xlabel="true drag [counts]",
        ylabel="RMS error [counts]",
        title="Lost runs leave a gap where drag is high",
        ylim=(0, None),
    )
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    splits = split_study()
    names = ("random rows", "whole designs", "new designs")
    for name, value in zip(names, splits.mean(axis=0)):
        print(f"split, {name}: RMSE {value:.2f} counts")
    curve = learning_curve()
    for n, (noisy, clean) in zip(TRAIN_SIZES, curve):
        print(f"{n:5d} designs: RMSE {noisy:.2f} on noisy, {clean:.2f} on exact labels")
    lost = lost_runs_study()
    print(f"drag above which runs are lost: {lost[2]:.1f} counts")
    for name, (low, high, bias) in zip(("all runs", "runs lost"), lost[3]):
        print(f"{name}: RMSE below {low:.2f}, above {high:.2f}, bias above {bias:+.2f}")
    use_note_style()
    figures = {"dataset_split_leakage.png": make_figure(splits, curve, lost)}
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
