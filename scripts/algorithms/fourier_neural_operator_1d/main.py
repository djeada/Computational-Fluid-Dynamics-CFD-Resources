"""Learn the solution operator of a periodic 1D PDE with one spectral convolution.

The operator G: f -> u of -nu u'' + u = f on the periodic unit interval is
diagonal in Fourier space, u_k = f_k / (1 + nu (2 pi k)^2). The script draws
random forcings on a 64-point grid, computes noisy solutions, and fits the
complex weight R_k of every retained Fourier mode |k| <= K by least squares.
This is the linear spectral part of a Fourier neural operator layer. The
learned layer is then applied to an unseen forcing on grids up to 2048 points
without retraining, which shows that its error does not depend on resolution.
A complete Fourier neural operator, with hand-written gradients, then learns the
nonlinear map u(0) -> u(T) of Burgers' equation and is tested outside its training
range. A last figure counts the fixed output functions that a moving front needs.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

NU = 0.01  # diffusion coefficient, [length^2] on a domain of length 1
N_TRAIN_GRID = 64  # grid points of the training data
N_TRAIN_SAMPLES = 200  # (forcing, solution) pairs in the training set
K_TRAIN_MAX = N_TRAIN_GRID // 2 - 1  # highest mode present in the training forcings
K_TEST_MAX = 48  # highest mode of the unseen test forcing (above training Nyquist)
SPECTRUM_K0 = 8.0  # forcing spectrum |f_k| ~ (1 + (k / k0)^2)^(-1)
NOISE_LEVEL = 1e-3  # std of the noise added to u, relative to std(u)
K_DEFAULT = 16  # retained modes in the main example
K_VALUES = (4, 8, 16, 31)  # truncation levels compared in the error panel
EVAL_GRIDS = (128, 256, 512, 1024, 2048)  # zero-shot evaluation resolutions
SEED = 0

BURGERS_NU = 0.01  # viscosity, on a domain of length 1
BURGERS_TIME = 0.3  # time between input and output
BURGERS_MODES = 4  # highest mode of the random initial states
FNO_SAMPLES = 400  # training pairs
FNO_WIDTH = 12  # channels
FNO_MODES = 16  # retained modes per layer
FNO_LAYERS = 3  # Fourier layers
FNO_EPOCHS = 150  # passes through the training set
FNO_BATCH = 20  # samples per optimiser step
FRONT_WIDTHS = (0.2, 0.05, 0.0125)  # widths of the moving fronts, domain length 1


def exact_multiplier(k, nu=NU):
    """Fourier symbol of the solution operator, 1 / (1 + nu (2 pi k)^2)."""
    return 1.0 / (1.0 + nu * (2.0 * np.pi * k) ** 2)


def random_coefficients(rng, n_samples, k_max, k0=SPECTRUM_K0):
    """Complex Fourier coefficients c_k, k = 0..k_max, of real random forcings."""
    k = np.arange(k_max + 1)
    amplitude = 1.0 / (1.0 + (k / k0) ** 2)
    shape = (n_samples, k_max + 1)
    coef = (rng.normal(size=shape) + 1j * rng.normal(size=shape)) * amplitude
    coef[:, 0] = coef[:, 0].real
    return coef


def synthesize(coef, n):
    """Sample f(x) = Re(c_0) + 2 sum_{k>=1} Re(c_k exp(2 pi i k x)) on n points.

    The function is defined independently of the grid, so the same forcing can
    be sampled at any resolution n > 2 k_max without aliasing.
    """
    k_max = coef.shape[-1] - 1
    if n <= 2 * k_max:
        raise ValueError(f"grid of {n} points cannot resolve mode {k_max}")
    spectrum = np.zeros(coef.shape[:-1] + (n // 2 + 1,), dtype=complex)
    spectrum[..., : k_max + 1] = coef * n
    spectrum[..., 0] = coef[..., 0].real * n
    return np.fft.irfft(spectrum, n=n, axis=-1)


def solve_exact(coef, nu=NU):
    """Fourier coefficients of the exact solution u for forcing coefficients coef."""
    return coef * exact_multiplier(np.arange(coef.shape[-1]), nu)


def fit_spectral_weights(f, u, n_modes):
    """Least-squares weights R_k minimising sum_i |u_ik - R_k f_ik|^2, k <= K.

    The objective decouples over modes, so each weight has the closed form
    R_k = sum_i conj(f_ik) u_ik / sum_i |f_ik|^2.
    """
    f_hat = np.fft.rfft(f, axis=-1)[:, : n_modes + 1]
    u_hat = np.fft.rfft(u, axis=-1)[:, : n_modes + 1]
    return (np.conj(f_hat) * u_hat).sum(axis=0) / (np.abs(f_hat) ** 2).sum(axis=0)


def spectral_convolution(weights, f):
    """Apply u = IFFT(R_k FFT(f)) for k <= K and zero for higher modes.

    The weights do not depend on the grid size, so the same layer runs at any
    resolution with at least 2K + 1 points.
    """
    n = f.shape[-1]
    n_modes = weights.size - 1
    f_hat = np.fft.rfft(f, axis=-1)
    u_hat = np.zeros_like(f_hat)
    u_hat[..., : n_modes + 1] = f_hat[..., : n_modes + 1] * weights
    return np.fft.irfft(u_hat, n=n, axis=-1)


def relative_l2(prediction, reference):
    return np.linalg.norm(prediction - reference) / np.linalg.norm(reference)


def make_training_set(rng):
    coef = random_coefficients(rng, N_TRAIN_SAMPLES, K_TRAIN_MAX)
    f = synthesize(coef, N_TRAIN_GRID)
    u = synthesize(solve_exact(coef), N_TRAIN_GRID)
    u = u + NOISE_LEVEL * np.std(u) * rng.normal(size=u.shape)
    return f, u


def zero_shot_errors(weights, test_coef):
    """Relative L2 error of the learned layer on each grid in EVAL_GRIDS."""
    errors = []
    for n in EVAL_GRIDS:
        f = synthesize(test_coef, n)
        u = synthesize(solve_exact(test_coef), n)
        errors.append(relative_l2(spectral_convolution(weights, f), u))
    return np.array(errors)


# --- Nonlinear operator: Burgers' equation u_t + u u_x = nu u_xx, u(0) -> u(T) ----


def burgers_initial(rng, n_samples):
    """Coefficients c_k of random initial states with modes 1 to BURGERS_MODES."""
    k = np.arange(BURGERS_MODES + 1)
    shape = (n_samples, k.size)
    coef = (rng.normal(size=shape) + 1j * rng.normal(size=shape)) * 0.25
    coef[:, 0] = 0.0
    return coef / np.maximum(k, 1)


def solve_burgers(u0, nu=BURGERS_NU, t_end=BURGERS_TIME, courant=0.4):
    """Pseudo-spectral solution at t_end, RK4 in time with an integrating factor."""
    n = u0.shape[-1]
    k = 2j * np.pi * np.arange(n // 2 + 1)
    keep = np.arange(n // 2 + 1) <= n // 3  # two-thirds rule against aliasing
    steps = int(np.ceil(t_end * n * max(np.abs(u0).max(), 1e-12) / courant))
    dt = t_end / steps
    half = np.exp(nu * (k**2).real * dt / 2)

    def rhs(u_hat):
        u = np.fft.irfft(u_hat, n=n, axis=-1)
        return -0.5 * k * keep * np.fft.rfft(u * u, axis=-1)

    u_hat = np.fft.rfft(u0, axis=-1) * keep
    for _ in range(steps):
        a = rhs(u_hat)
        b = rhs(half * (u_hat + 0.5 * dt * a))
        c = rhs(half * u_hat + 0.5 * dt * b)
        d = rhs(half**2 * u_hat + dt * half * c)
        u_hat = half**2 * u_hat + dt / 6 * (half**2 * a + 2 * half * (b + c) + d)
    return np.fft.irfft(u_hat, n=n, axis=-1)


def burgers_pairs(coef, n, n_fine=256):
    """Initial and final states on n points, computed on a finer grid."""
    u0 = synthesize(coef, n_fine)
    return u0[:, :: n_fine // n], solve_burgers(u0)[:, :: n_fine // n]


def init_fno(rng, width=FNO_WIDTH, n_modes=FNO_MODES, n_layers=FNO_LAYERS):
    """Weights: lifting P, per layer (R, W, b), projection Q. R is complex."""
    scale = 1.0 / np.sqrt(width)
    layers = []
    for _ in range(n_layers):
        shape = (n_modes + 1, width, width)
        r = 0.5 * scale * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
        r[0] = r[0].real
        layers += [r, scale * rng.normal(size=(width, width)), np.zeros(width)]
    lifting = rng.normal(size=(1, width))
    return [lifting, *layers, scale * rng.normal(size=(width, 1))]


def spectral_product(r, v):
    """irfft(rfft(v) R) over the grid axis 1 for v of shape (samples, n, channels)."""
    n, m = v.shape[1], r.shape[0]
    v_hat = np.fft.rfft(v, axis=1)
    out = np.zeros(v_hat.shape[:2] + (r.shape[2],), dtype=complex)
    out[:, :m] = np.einsum("bkj,kji->bki", v_hat[:, :m], r)
    return np.fft.irfft(out, n=n, axis=1), v_hat[:, :m]


def fno_forward(params, u0):
    """Network output on the grid of u0, and the values needed for the gradient."""
    v = u0[..., None] @ params[0]
    cache = [(u0[..., None], None)]
    for r, w, b in zip(params[1:-1:3], params[2:-1:3], params[3:-1:3]):
        spectral, v_hat = spectral_product(r, v)
        cache.append((v, v_hat))
        v = np.tanh(spectral + v @ w + b)
    cache.append((v, None))
    return (v @ params[-1])[..., 0], cache


def fno_gradient(params, cache, g):
    """Gradient of a loss with dL/d(output) = g with respect to every parameter.

    For complex weights the returned array is dL/dRe(R) + i dL/dIm(R).
    """
    n = g.shape[1]
    grads = [None] * len(params)
    g = g[..., None]
    grads[-1] = np.einsum("bxj,bxi->ji", cache[-1][0], g)
    g = g @ params[-1].T
    for layer in range((len(params) - 2) // 3 - 1, -1, -1):
        i = 1 + 3 * layer
        r, w = params[i], params[i + 1]
        g = g * (1.0 - cache[layer + 2][0] ** 2)  # derivative of tanh
        v, v_hat = cache[layer + 1]
        g_hat = np.fft.rfft(g, axis=1)[:, : r.shape[0]]
        weight = np.where(np.arange(r.shape[0]) == 0, 1.0, 2.0) / n
        grads[i] = np.einsum("bkj,bki,k->kji", v_hat.conj(), g_hat, weight)
        grads[i + 1] = np.einsum("bxj,bxi->ji", v, g)
        grads[i + 2] = g.sum(axis=(0, 1))
        g = spectral_product(r.conj().transpose(0, 2, 1), g)[0] + g @ w.T
    grads[0] = np.einsum("bxj,bxi->ji", cache[0][0], g)
    return grads


def fno_loss(prediction, target):
    """Mean squared error relative to the variance of the target, and dL/d(output)."""
    scale = np.mean(target**2)
    difference = prediction - target
    return np.mean(difference**2) / scale, 2 * difference / (difference.size * scale)


def train_fno(u0, u1, epochs=FNO_EPOCHS, batch=FNO_BATCH, seed=SEED):
    """Adam with a decaying step on random batches; returns the weights."""
    rng = np.random.default_rng(seed)
    params = init_fno(rng)
    m = [np.zeros_like(p) for p in params]
    v = [np.zeros(p.shape) for p in params]
    n_steps = epochs * (len(u0) // batch)
    for step in range(1, n_steps + 1):
        if (step - 1) % (len(u0) // batch) == 0:
            order = rng.permutation(len(u0))
        pick = order[:batch]
        order = np.roll(order, -batch)
        prediction, cache = fno_forward(params, u0[pick])
        grads = fno_gradient(params, cache, fno_loss(prediction, u1[pick])[1])
        rate = 1e-2 * 0.01 ** (step / n_steps)
        for i, grad in enumerate(grads):
            m[i] = 0.9 * m[i] + 0.1 * grad
            v[i] = 0.999 * v[i] + 0.001 * np.abs(grad) ** 2
            size = np.sqrt(v[i] / (1 - 0.999**step)) + 1e-8
            params[i] = params[i] - rate * m[i] / (1 - 0.9**step) / size
    return params


def mean_relative_error(prediction, truth):
    """Relative L2 error of each sample, averaged over the samples."""
    norms = np.linalg.norm(truth, axis=-1)
    return np.mean(np.linalg.norm(prediction - truth, axis=-1) / norms)


def burgers_study():
    """Train both operators and test them on new data, grids and amplitudes."""
    rng = np.random.default_rng(SEED)
    u0, u1 = burgers_pairs(burgers_initial(rng, FNO_SAMPLES), N_TRAIN_GRID)
    linear = fit_spectral_weights(u0, u1, FNO_MODES)
    params = train_fno(u0, u1)
    test = burgers_initial(rng, 100)
    study = {"linear": linear, "params": params, "test": test, "grids": {}}
    for n in (64, 128, 256):
        a, b = burgers_pairs(test, n)
        study["grids"][n] = mean_relative_error(fno_forward(params, a)[0], b)
    study["amplitude"] = {"factor": np.array([0.25, 0.5, 1.0, 1.5, 2.0, 3.0])}
    names = ("one linear layer", "Fourier neural operator", "solver on 64 points")
    study["amplitude"].update({name: [] for name in names})
    for factor in study["amplitude"]["factor"]:
        a, b = burgers_pairs(factor * test, 64)
        predictions = (
            spectral_convolution(linear, a),
            fno_forward(params, a)[0],
            solve_burgers(a),
        )
        for name, prediction in zip(names, predictions):
            study["amplitude"][name].append(mean_relative_error(prediction, b))
    return study


def basis_errors(ranks, widths=FRONT_WIDTHS):
    """Best possible relative error of an output built from p fixed functions.

    The outputs are fronts tanh((x - s) / width) at random positions s. The optimal
    functions are the left singular vectors of many samples, as in POD.
    """
    x = np.linspace(0.0, 1.0, 1001)
    s = np.random.default_rng(SEED).uniform(0.2, 0.8, 500)[:, None]
    curves = {}
    for width in widths:
        fronts = np.tanh((x - s) / width)
        energy = np.linalg.svd(fronts - fronts.mean(axis=0), compute_uv=False) ** 2
        tail = np.append(np.cumsum(energy[::-1])[::-1], 0.0)
        curves[width] = np.sqrt(tail[list(ranks)] / tail[0])
    return curves


# --- Figures ---------------------------------------------------------------------


def plot_results(f_train, u_train, test_coef):
    """The learned multiplier, one prediction on two grids, and the grid test."""
    weights = fit_spectral_weights(f_train, u_train, K_DEFAULT)
    k_dense = np.linspace(0, K_TEST_MAX, 400)
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.4))
    ax = axs[0]
    ax.semilogy(k_dense, exact_multiplier(k_dense), color=C.blue, label="exact")
    ax.semilogy(np.abs(weights), "o", color=C.orange, ms=5, label="learned")
    ax.axvline(K_DEFAULT, color=C.gray, ls=":", lw=1.2)
    ax.text(K_DEFAULT + 1, 0.3, "no weights\nbeyond here", color=C.gray, size=10)
    ax.set(xlabel="wavenumber k", ylabel="factor from forcing to solution")
    ax.set_title("The layer finds the multiplier")
    ax.legend(fontsize=10, loc="lower left")

    ax = axs[1]
    for n, style in ((2048, "-"), (128, "o")):
        x = np.arange(n) / n
        f = synthesize(test_coef, n)[0]
        if style == "-":
            ax.plot(x, synthesize(solve_exact(test_coef), n)[0], color=C.blue, lw=3)
        else:
            y = spectral_convolution(weights, f)
            ax.plot(x[::3], y[::3], style, color=C.orange, ms=4)
    ax.plot([], [], color=C.blue, lw=3, label="exact")
    ax.plot([], [], "o", color=C.orange, ms=4, label="learned, 128 points")
    ax.set(xlabel="x", ylabel="solution u")
    ax.set_title("A new forcing on a finer grid")
    ax.legend(fontsize=10)

    ax = axs[2]
    for n_modes, color in zip(K_VALUES, (C.red, C.violet, C.orange, C.aqua)):
        fitted = fit_spectral_weights(f_train, u_train, n_modes)
        errors = zero_shot_errors(fitted, test_coef)
        ax.loglog(EVAL_GRIDS, errors, "o-", color=color, label=f"K = {n_modes}")
    ax.set_xticks(EVAL_GRIDS, [str(n) for n in EVAL_GRIDS])
    ax.minorticks_off()
    ax.set_ylim(1e-4, 1)
    ax.set(xlabel="grid points at evaluation", ylabel="relative error")
    ax.set_title("Modes matter, the grid does not")
    ax.legend(fontsize=10, ncol=4, loc="upper center", handlelength=1, columnspacing=1)
    fig.tight_layout()
    return fig


def plot_burgers(study):
    """One prediction of both operators, and the error against the amplitude."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    u0, u1 = burgers_pairs(study["test"], 64)
    pick = int(np.argmax(np.abs(np.diff(u1, axis=1)).max(axis=1)))
    x = np.arange(64) / 64
    left.plot(x, u0[pick], ":", color=C.gray, lw=1.5, label="initial state")
    left.plot(x, u1[pick], color=C.blue, lw=3, label="solver, fine grid")
    linear = spectral_convolution(study["linear"], u0[pick])
    left.plot(x, linear, color=C.red, lw=1.5, label="one linear layer")
    network = fno_forward(study["params"], u0[pick][None])[0][0]
    left.plot(x, network, "--", color=C.orange, label="neural operator")
    left.set(xlabel="x", ylabel="u")
    left.set_title("The steepest of 100 new cases")
    left.legend(fontsize=10)

    curves = study["amplitude"]
    styles = zip(list(curves)[1:], (C.red, C.orange, C.blue), "s^o")
    for name, color, marker in styles:
        right.semilogy(curves["factor"], curves[name], marker=marker, color=color)
        right.lines[-1].set_label(name)
    right.axvline(1.0, color=C.gray, ls=":", lw=1.2)
    right.text(1.05, 3e-7, "training", color=C.gray, size=10)
    right.set(xlabel="amplitude relative to training", ylabel="mean relative error")
    right.set_title("Stronger waves than in training")
    right.legend(fontsize=10, loc="lower right")
    fig.tight_layout()
    return fig


def plot_basis(ranks=range(0, 61)):
    """Error of the best linear combination of p fixed output functions."""
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    curves = basis_errors(ranks).items()
    for (width, curve), color in zip(curves, (C.blue, C.violet, C.red)):
        ax.semilogy(ranks, curve, color=color, label=f"front of width {width:g}")
    ax.set(xlabel="number p of fixed output functions", ylabel="best relative error")
    ax.set_title("The sharper a moving front, the more functions it needs")
    ax.legend(fontsize=11)
    ax.set_ylim(1e-3, 1.3)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    rng = np.random.default_rng(SEED)
    f_train, u_train = make_training_set(rng)
    test_coef = random_coefficients(rng, 1, K_TEST_MAX)

    for n_modes in K_VALUES:
        weights = fit_spectral_weights(f_train, u_train, n_modes)
        exact = exact_multiplier(np.arange(n_modes + 1))
        weight_error = np.max(np.abs(weights - exact) / exact)
        errors = zero_shot_errors(weights, test_coef)
        print(
            f"K = {n_modes:2d}: max relative weight error {weight_error:.1e}, "
            "zero-shot rel. L2 error on N = "
            + ", ".join(f"{n}: {e:.2e}" for n, e in zip(EVAL_GRIDS, errors))
        )

    study = burgers_study()
    n_real = sum(p.size * (2 if np.iscomplexobj(p) else 1) for p in study["params"])
    print(f"\nBurgers: Fourier neural operator with {n_real} real weights")
    for n, error in study["grids"].items():
        print(f"evaluated on {n:3d} points: mean relative error {error:.4f}")
    curves = study["amplitude"]
    print("amplitude".ljust(26) + "".join(f"{f:9.2f}" for f in curves["factor"]))
    for name in list(curves)[1:]:
        print(name.ljust(26) + "".join(f"{e:9.4f}" for e in curves[name]))

    figures = {
        "fourier_neural_operator_1d.png": plot_results(f_train, u_train, test_coef),
        "fno_burgers.png": plot_burgers(study),
        "fno_fixed_basis.png": plot_basis(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
