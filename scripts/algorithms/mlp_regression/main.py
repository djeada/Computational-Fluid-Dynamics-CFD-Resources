"""Fit a lift curve with stall using a numpy MLP, hand-written backprop and Adam.

Eighty noisy samples of a synthetic lift curve C_L(alpha) (thin-airfoil slope
blended into flat-plate post-stall lift) are split into 60 training and 20
validation points. A 1-32-32-1 tanh network is trained full-batch with Adam on
the mean-squared error. Further figures show a network of two neurons that can be
followed by hand, three ways to spoil the training, and a comparison with a
smoothing spline, a quadratic and kriging.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.interpolate import make_smoothing_spline
from scipy.optimize import minimize

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 0
N_SAMPLES = 80  # noisy C_L samples
N_VALIDATION = 20  # samples held out for validation
ALPHA_MIN, ALPHA_MAX = -10.0, 25.0  # angle-of-attack range, degrees
ALPHA_STALL = 14.0  # centre of the attached/separated blend, degrees
STALL_SHARPNESS = 0.6  # steepness of the blend, 1/degree
NOISE_STD = 0.03  # standard deviation of the C_L noise (dimensionless)
HIDDEN_LAYERS = (32, 32)  # neurons per hidden layer
EPOCHS = 2000  # full-batch Adam iterations
LEARNING_RATE = 1e-2  # initial Adam step size
FINAL_LEARNING_RATE = 1e-4  # step size after the last epoch (exponential decay)
SNAPSHOT_EPOCHS = (30, 150, EPOCHS)  # epochs whose prediction is plotted

HAND_X, HAND_Y = 0.5, 0.5  # the single sample of the two-neuron example
HAND_STEP = 0.1  # gradient-descent step of the two-neuron example

FAMILY_LOW = np.array([-10.0, 0.0, 5.0])  # alpha [deg], camber [-], log10 Re [-]
FAMILY_HIGH = np.array([25.0, 0.06, 7.0])
FAMILY_SIZES = (15, 30, 60, 120, 240)  # training-set sizes compared
FAMILY_REPEATS = 5  # independent training sets per size


def lift_coefficient(alpha_deg):
    """Synthetic lift curve: 2*pi*alpha before stall, sin(2*alpha) after it."""
    alpha = np.radians(alpha_deg)
    attached = 2.0 * np.pi * alpha
    separated = np.sin(2.0 * alpha)
    blend = 1.0 / (1.0 + np.exp(-STALL_SHARPNESS * (alpha_deg - ALPHA_STALL)))
    return (1.0 - blend) * attached + blend * separated


def make_dataset(seed=SEED):
    """Return (alpha_train, cl_train, alpha_val, cl_val) as column vectors."""
    rng = np.random.default_rng(seed)
    alpha = rng.uniform(ALPHA_MIN, ALPHA_MAX, N_SAMPLES)
    cl = lift_coefficient(alpha) + NOISE_STD * rng.standard_normal(N_SAMPLES)
    order = rng.permutation(N_SAMPLES)
    val, train = order[:N_VALIDATION], order[N_VALIDATION:]
    return alpha[train, None], cl[train, None], alpha[val, None], cl[val, None]


def scale_alpha(alpha_deg):
    """Map the angle-of-attack range linearly onto [-1, 1]."""
    return 2.0 * (alpha_deg - ALPHA_MIN) / (ALPHA_MAX - ALPHA_MIN) - 1.0


def init_params(layer_sizes, rng):
    """Xavier (Glorot) normal weights and zero biases for each layer."""
    params = []
    for n_in, n_out in zip(layer_sizes[:-1], layer_sizes[1:]):
        weight = rng.standard_normal((n_in, n_out)) * np.sqrt(2.0 / (n_in + n_out))
        params.append((weight, np.zeros(n_out)))
    return params


def forward(params, x):
    """Return the network output and the layer activations needed by backward.

    Hidden layers use tanh, the output layer is linear. Rows of x are samples.
    """
    activations = [x]
    a = x
    for index, (weight, bias) in enumerate(params):
        z = a @ weight + bias
        a = z if index == len(params) - 1 else np.tanh(z)
        activations.append(a)
    return a, activations


def mse_loss(prediction, target):
    """Mean-squared error over all samples and outputs."""
    return float(np.mean((prediction - target) ** 2))


def backward(params, activations, target):
    """Gradients of the mean-squared error with respect to every (W, b).

    delta_L = 2 (y_hat - y) / N for the linear output; going back one layer,
    delta_{l-1} = (delta_l W_l^T) * (1 - a_{l-1}^2) for tanh.
    """
    prediction = activations[-1]
    delta = 2.0 * (prediction - target) / prediction.size
    grads = [None] * len(params)
    for index in range(len(params) - 1, -1, -1):
        weight, _ = params[index]
        a_prev = activations[index]
        grads[index] = (a_prev.T @ delta, delta.sum(axis=0))
        if index > 0:
            delta = (delta @ weight.T) * (1.0 - a_prev**2)
    return grads


class Adam:
    """Adam optimiser (Kingma and Ba, 2015) for a list of (W, b) tuples."""

    def __init__(self, params, lr=LEARNING_RATE, beta1=0.9, beta2=0.999, eps=1e-8):
        self.lr, self.beta1, self.beta2, self.eps = lr, beta1, beta2, eps
        self.m = [np.zeros_like(p) for pair in params for p in pair]
        self.v = [np.zeros_like(p) for pair in params for p in pair]
        self.t = 0

    def step(self, params, grads):
        """Return updated parameters after one Adam step."""
        self.t += 1
        flat_p = [p for pair in params for p in pair]
        flat_g = [g for pair in grads for g in pair]
        updated = []
        for i, (p, g) in enumerate(zip(flat_p, flat_g)):
            self.m[i] = self.beta1 * self.m[i] + (1.0 - self.beta1) * g
            self.v[i] = self.beta2 * self.v[i] + (1.0 - self.beta2) * g**2
            m_hat = self.m[i] / (1.0 - self.beta1**self.t)
            v_hat = self.v[i] / (1.0 - self.beta2**self.t)
            updated.append(p - self.lr * m_hat / (np.sqrt(v_hat) + self.eps))
        return [(updated[2 * k], updated[2 * k + 1]) for k in range(len(params))]


def train(
    params,
    x_train,
    y_train,
    epochs=EPOCHS,
    lr=LEARNING_RATE,
    lr_final=None,
    x_val=None,
    y_val=None,
    snapshot_epochs=(),
):
    """Full-batch Adam training on the mean-squared error.

    The step size decays exponentially from lr to lr_final (constant if
    lr_final is None).
    Returns the final parameters, a history dict with the training (and, if
    given, validation) loss after every epoch, and a dict of parameter copies
    at the requested snapshot epochs.
    """
    optimiser = Adam(params, lr=lr)
    history = {"train": np.empty(epochs), "val": np.empty(epochs)}
    snapshots = {}
    decay = 1.0 if lr_final is None else (lr_final / lr) ** (1.0 / max(epochs - 1, 1))
    for epoch in range(1, epochs + 1):
        optimiser.lr = lr * decay ** (epoch - 1)
        _, activations = forward(params, x_train)
        params = optimiser.step(params, backward(params, activations, y_train))
        history["train"][epoch - 1] = mse_loss(forward(params, x_train)[0], y_train)
        history["val"][epoch - 1] = (
            mse_loss(forward(params, x_val)[0], y_val) if x_val is not None else np.nan
        )
        if epoch in snapshot_epochs:
            snapshots[epoch] = [(w.copy(), b.copy()) for w, b in params]
    return params, history, snapshots


def fit_lift_curve(seed=SEED, epochs=EPOCHS):
    """Train on the synthetic lift-curve data and return everything to plot."""
    alpha_tr, cl_tr, alpha_va, cl_va = make_dataset(seed)
    cl_mean, cl_std = cl_tr.mean(), cl_tr.std()
    x_tr, x_va = scale_alpha(alpha_tr), scale_alpha(alpha_va)
    y_tr, y_va = (cl_tr - cl_mean) / cl_std, (cl_va - cl_mean) / cl_std

    rng = np.random.default_rng(seed + 1)
    params = init_params((1, *HIDDEN_LAYERS, 1), rng)
    snapshot_epochs = tuple(e for e in SNAPSHOT_EPOCHS if e <= epochs)
    params, history, snapshots = train(
        params,
        x_tr,
        y_tr,
        epochs,
        LEARNING_RATE,
        FINAL_LEARNING_RATE,
        x_va,
        y_va,
        snapshot_epochs,
    )
    # Report losses in physical units: MSE scales with the output variance.
    history = {key: value * cl_std**2 for key, value in history.items()}

    def predict(p, alpha_deg):
        return forward(p, scale_alpha(alpha_deg))[0] * cl_std + cl_mean

    return {
        "data": (alpha_tr, cl_tr, alpha_va, cl_va),
        "params": params,
        "history": history,
        "snapshots": snapshots,
        "predict": predict,
    }


def hand_network():
    """A 1-2-1 network, u = tanh(2x + 1) - tanh(2x - 1): two steps that make a bump."""
    return [
        (np.array([[2.0, 2.0]]), np.array([1.0, -1.0])),
        (np.array([[1.0], [-1.0]]), np.array([0.0])),
    ]


def hand_gradients(params, x=HAND_X, y=HAND_Y):
    """Gradients of the half squared error of one sample, l = (u - y)^2 / 2."""
    _, activations = forward(params, np.array([[x]]))
    return [
        (gw / 2, gb / 2)
        for gw, gb in backward(params, activations, np.array([[y]]))  # of (u - y)^2
    ]


def gradient_check(steps, x=HAND_X, y=HAND_Y):
    """Relative errors of forward and central differences for dl/dw_2."""

    def loss(shift):
        params = hand_network()
        params[0][0][0, 1] += shift
        return 0.5 * (forward(params, np.array([[x]]))[0][0, 0] - y) ** 2

    exact = hand_gradients(hand_network(), x, y)[0][0][0, 1]
    forward_difference = [(loss(h) - loss(0.0)) / h for h in steps]
    central_difference = [(loss(h) - loss(-h)) / (2 * h) for h in steps]
    return (
        np.abs(np.array(forward_difference) / exact - 1.0),
        np.abs(np.array(central_difference) / exact - 1.0),
    )


def spoiled_trainings(seed=SEED, epochs=EPOCHS):
    """Train the same network on the same data properly and in three wrong ways.

    Returns {label: (training RMSE history in units of C_L, prediction function)}.
    """
    alpha, cl, _, _ = make_dataset(seed)
    mean, std = cl.mean(), cl.std()
    sizes = (1, *HIDDEN_LAYERS, 1)
    good = init_params(sizes, np.random.default_rng(seed + 1))
    cases = {
        "scaled, Xavier weights": (good, scale_alpha),
        "all weights equal": ([(0 * w + 0.1, b) for w, b in good], scale_alpha),
        "weights 20 times larger": ([(20 * w, b) for w, b in good], scale_alpha),
        "angle in degrees, unscaled": (good, lambda a: a),
    }
    results = {}
    for label, (params, scale) in cases.items():
        params, history, _ = train(
            params,
            scale(alpha),
            (cl - mean) / std,
            epochs,
            LEARNING_RATE,
            FINAL_LEARNING_RATE,
        )

        def predict(a, params=params, scale=scale):
            return forward(params, scale(a))[0] * std + mean

        results[label] = (np.sqrt(history["train"]) * std, predict)
    return results


def lift_family(x):
    """Synthetic lift for rows (alpha [deg], camber, log10 Re).

    Camber m shifts the zero-lift angle by 2m radians, roughly as in thin-airfoil
    theory; a higher Reynolds number delays stall. The trend is invented.
    """
    alpha, camber, log_re = np.asarray(x).T
    effective = np.radians(alpha) + 2.0 * camber
    stall = 10.0 + 2.5 * (log_re - 5.0)
    blend = 1.0 / (1.0 + np.exp(-STALL_SHARPNESS * (alpha - stall)))
    return (1 - blend) * 2 * np.pi * effective + blend * np.sin(2 * effective)


def quadratic_model(x, y):
    """Least-squares polynomial with all terms up to degree two."""

    def basis(z):
        i, j = np.triu_indices(z.shape[1])
        return np.hstack([np.ones((len(z), 1)), z, z[:, i] * z[:, j]])

    coef = np.linalg.lstsq(basis(x), y, rcond=None)[0]
    return lambda z: basis(z) @ coef


def kriging_model(x, y):
    """Kriging with a constant mean, one length per input and a fitted nugget."""
    n = len(y)

    def covariance(a, b, log_length):
        d2 = (((a[:, None] - b) / np.exp(log_length)) ** 2).sum(-1)
        return np.exp(-0.5 * d2)

    def fit(p):
        k = covariance(x, x, p[:-1]) + np.exp(p[-1]) * np.eye(n)
        chol = np.linalg.cholesky(k)

        def solve(rhs):
            return np.linalg.solve(chol.T, np.linalg.solve(chol, rhs))

        mean = solve(y).sum() / solve(np.ones(n)).sum()
        weights = solve(y - mean)
        variance = (y - mean) @ weights / n
        value = 0.5 * n * np.log(variance) + np.log(np.diag(chol)).sum()
        return value, mean, weights

    d = x.shape[1]
    bounds = [(-3.0, 3.0)] * d + [(-16.0, 0.0)]
    starts = [np.append(np.full(d, s), -6.0) for s in (-1.0, 0.5)]
    best = min(
        (minimize(lambda p: fit(p)[0], p0, bounds=bounds) for p0 in starts),
        key=lambda r: r.fun,
    ).x
    _, mean, weights = fit(best)
    return lambda z: mean + covariance(z, x, best[:-1]) @ weights


def network_model(x, y, seed, epochs=EPOCHS):
    """The MLP of this script with inputs in [-1, 1] and a standardised output."""
    params = init_params(
        (x.shape[1], *HIDDEN_LAYERS, 1), np.random.default_rng(seed + 1)
    )
    target = (y[:, None] - y.mean()) / y.std()
    params, _, _ = train(params, x, target, epochs, LEARNING_RATE, FINAL_LEARNING_RATE)
    return lambda z: forward(params, z)[0][:, 0] * y.std() + y.mean()


def compare_with_classical(sizes=FAMILY_SIZES, repeats=FAMILY_REPEATS):
    """Median RMSE on 2000 unseen points of the family against the number of runs."""
    span = FAMILY_HIGH - FAMILY_LOW
    test = np.random.default_rng(999).uniform(-1, 1, (2000, 3))
    truth = lift_family(FAMILY_LOW + 0.5 * (test + 1) * span)
    errors = {"quadratic": [], "kriging": [], "network": []}
    for n in sizes:
        trials = {name: [] for name in errors}
        for seed in range(repeats):
            rng = np.random.default_rng([seed, n])
            x = rng.uniform(-1, 1, (n, 3))
            y = lift_family(FAMILY_LOW + 0.5 * (x + 1) * span)
            y = y + NOISE_STD * rng.standard_normal(n)
            models = {
                "quadratic": quadratic_model(x, y),
                "kriging": kriging_model(x, y),
                "network": network_model(x, y, seed),
            }
            for name, model in models.items():
                trials[name].append(np.sqrt(np.mean((model(test) - truth) ** 2)))
        for name, values in trials.items():
            errors[name].append(np.median(values))
    return {name: np.array(values) for name, values in errors.items()}


def plot_hand_network():
    """The two neurons and their sum, and the test of the gradient."""
    x = np.linspace(-2.5, 2.5, 300)[:, None]
    params = hand_network()
    hidden = forward(params, x)[1][1]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    left.plot(x, hidden[:, 0], "--", color=C.gray, lw=1.5, label="first neuron")
    left.plot(x, -hidden[:, 1], ":", color=C.gray, lw=1.5, label="second, times -1")
    left.plot(x, forward(params, x)[0], color=C.blue, lw=3, label="sum: the output")
    left.plot(HAND_X, HAND_Y, "o", color=C.orange, ms=9, label="the sample")
    left.set(xlabel="input x", ylabel="value", ylim=(-1.15, 2.3))
    left.set_title("Two steps make a bump")
    left.legend(loc="upper left", fontsize=10, ncol=2)

    steps = np.logspace(-13, 0, 53)
    first, second = gradient_check(steps)
    right.loglog(steps, first + 1e-17, color=C.orange, label="forward difference")
    right.loglog(steps, second + 1e-17, color=C.blue, label="central difference")
    right.set(xlabel="step h", ylabel="relative error of the difference")
    right.set_title("Checking a gradient")
    right.set_ylim(1e-13, 10)
    right.legend(loc="lower left", fontsize=10)
    fig.tight_layout()
    return fig


def plain_log_axis(ax, ticks):
    """Label a short logarithmic y-axis with ordinary numbers."""
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.yaxis.set_minor_formatter(NullFormatter())


def make_figure(result):
    """Prediction during training and the two loss histories."""
    alpha_tr, cl_tr, alpha_va, cl_va = result["data"]
    alpha = np.linspace(ALPHA_MIN, ALPHA_MAX, 400)[:, None]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8))
    left.plot(alpha_tr, cl_tr, "o", color="#a0a0a0", ms=4, label="training samples")
    left.plot(alpha, lift_coefficient(alpha), color=C.ink, lw=1, label="truth")
    styles = zip((C.violet, C.aqua, C.orange), (1.8, 1.8, 2.5))
    for (color, width), (epoch, params) in zip(styles, result["snapshots"].items()):
        curve = result["predict"](params, alpha)
        left.plot(alpha, curve, color=color, lw=width, label=f"epoch {epoch}")
    left.set(xlabel=r"angle of attack $\alpha$ [$^\circ$]", ylabel="lift coefficient")
    left.set_title("Smooth trends first, the peak last")
    left.legend(fontsize=10, loc="lower right")

    history = {key: np.sqrt(value) for key, value in result["history"].items()}
    epochs = np.arange(1, history["train"].size + 1)
    right.loglog(epochs, history["train"], color=C.blue, label="training")
    right.loglog(epochs, history["val"], color=C.orange, label="validation")
    right.axhline(NOISE_STD, color=C.gray, ls="--", lw=1.2)
    right.text(1.2, NOISE_STD * 1.06, "scatter of the data", color=C.gray, size=10)
    right.set(xlabel="epoch", ylabel="RMS error in $C_L$")
    right.set_title("The curves part near the noise")
    plain_log_axis(right, (0.02, 0.05, 0.1, 0.2, 0.5))
    right.legend(fontsize=10)
    fig.tight_layout()
    return fig


def plot_spoiled(results):
    """Loss histories and predictions of the proper and the spoiled trainings."""
    alpha_tr, cl_tr, _, _ = make_dataset()
    alpha = np.linspace(ALPHA_MIN, ALPHA_MAX, 600)[:, None]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8))
    right.plot(alpha_tr, cl_tr, "o", color="#a0a0a0", ms=4)
    colors = (C.blue, C.orange, C.red, C.violet)
    for color, (label, (history, predict)) in zip(colors, results.items()):
        left.loglog(np.arange(1, history.size + 1), history, color=color, label=label)
        right.plot(alpha, predict(alpha), color=color, lw=1.8)
    left.set(xlabel="epoch", ylabel="RMS training error in $C_L$", ylim=(None, 60))
    left.set_title("The same network, four starts")
    left.legend(fontsize=10, loc="upper right")
    right.set(xlabel=r"angle of attack $\alpha$ [$^\circ$]", ylabel="lift coefficient")
    right.set_title("What each of them learned")
    right.set_ylim(-1.4, 1.6)
    fig.tight_layout()
    return fig


def plot_versus_classical(errors, sizes=FAMILY_SIZES):
    """Behaviour outside the data, and the error against the number of runs."""
    alpha_tr, cl_tr, _, _ = make_dataset()
    alpha = np.linspace(-25.0, 45.0, 500)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8))
    left.axvspan(ALPHA_MIN, ALPHA_MAX, color="#f3f3f3", lw=0)
    x, y = scale_alpha(alpha_tr), cl_tr[:, 0]
    for seed in range(5):
        curve = network_model(x, y, seed)(scale_alpha(alpha[:, None]))
        label = "network, five starts" if seed == 0 else None
        left.plot(alpha, curve, color=C.orange, lw=1.3, label=label)
    order = np.argsort(alpha_tr[:, 0])
    spline = make_smoothing_spline(alpha_tr[order, 0], y[order])
    left.plot(alpha, spline(alpha), color=C.violet, lw=1.8, label="smoothing spline")
    left.plot(alpha, lift_coefficient(alpha), color=C.ink, lw=1, label="truth")
    left.text(7.5, -2.35, "data only here", color=C.gray, ha="center", size=10)
    left.set(xlabel=r"angle of attack $\alpha$ [$^\circ$]", ylabel="lift coefficient")
    left.set_ylim(-2.6, 2.6)
    left.set_title("Outside the data each start differs")
    left.legend(fontsize=10, loc="upper left")

    styles = zip(errors.items(), (C.gray, C.violet, C.orange), "s^o")
    for (name, values), color, marker in styles:
        right.loglog(sizes, values, marker=marker, color=color, label=name)
    right.axhline(NOISE_STD, color=C.gray, ls="--", lw=1.2)
    right.text(sizes[0], NOISE_STD * 1.06, "noise of one run", color=C.gray, size=10)
    right.set_xticks(sizes, [str(n) for n in sizes])
    right.minorticks_off()
    right.set(xlabel="number of training runs", ylabel="RMS error in $C_L$")
    plain_log_axis(right, (0.02, 0.05, 0.1, 0.2))
    right.set_title("Few runs: kriging. Many runs: network")
    right.legend(fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    result = fit_lift_curve()
    train_mse, val_mse = result["history"]["train"][-1], result["history"]["val"][-1]
    print(f"final training RMSE   = {np.sqrt(train_mse):.4f}")
    print(f"final validation RMSE = {np.sqrt(val_mse):.4f}")
    print(f"noise standard deviation = {NOISE_STD:.4f}")
    spoiled = spoiled_trainings()
    for label, (history, _) in spoiled.items():
        print(f"{label:28s} final training RMSE {history[-1]:.4f}")
    errors = compare_with_classical()
    print("runs      " + "".join(f"{n:8d}" for n in FAMILY_SIZES))
    for name, values in errors.items():
        print(f"{name:10s}" + "".join(f"{v:8.4f}" for v in values))

    figures = {
        "mlp_hand_network.png": plot_hand_network(),
        "mlp_regression.png": make_figure(result),
        "mlp_spoiled_training.png": plot_spoiled(spoiled),
        "mlp_versus_classical.png": plot_versus_classical(errors),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
