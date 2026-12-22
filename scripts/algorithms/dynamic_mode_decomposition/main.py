"""Exact dynamic mode decomposition (DMD) of a synthetic three-mode wave field.

A real 1D field u(x, t) is built from three travelling wave packets with known
angular frequencies and growth rates, and Gaussian noise is added. Exact DMD
(Tu et al. 2014) is fitted to the first half of the record, and the figure
shows the singular value spectrum, the DMD eigenvalues against the unit circle
and the true ones, the recovered spatial modes, and the error of the DMD
reconstruction and forecast beyond the training window. A second figure shows
two ways to be misled: noise, which makes exact DMD report too much damping
(forward-backward and total-least-squares DMD correct this), and snapshots
taken too far apart, which fold a frequency onto a wrong one.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 0
N_X = 200  # grid points on x in [-10, 10]
X_MIN, X_MAX = -10.0, 10.0  # domain (m)
DT = 0.05  # snapshot spacing (s)
N_TRAIN = 200  # snapshots used to fit DMD (t = 0 ... 9.95 s)
N_TOTAL = 400  # snapshots generated (forecast to t = 19.95 s)
NOISE_STD = 0.02  # standard deviation of additive noise (field units)
RANK = 6  # DMD truncation rank: three conjugate pairs

NOISE_LEVELS = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3)  # noise of the bias study
N_NOISE_DRAWS = 20  # noise realizations per level
SPACINGS = np.linspace(0.05, 1.5, 59)  # snapshot spacings of the aliasing study (s)

# Each packet: (amplitude, growth rate (1/s), angular frequency (rad/s),
# envelope centre (m), envelope width (m), carrier wavenumber (rad/m)).
MODES = [
    (1.0, 0.00, 2.0, -4.0, 1.5, 1.5),
    (0.8, -0.15, 5.0, 0.0, 1.0, 0.6),
    (0.4, 0.05, 8.0, 4.0, 1.2, -2.5),
]


def true_spatial_modes(x):
    """Complex spatial shapes phi_k(x) = A_k exp(-(x - c_k)^2 / w_k^2) exp(i k_k x)."""
    return np.column_stack(
        [
            amp * np.exp(-(((x - centre) / width) ** 2)) * np.exp(1j * wavenumber * x)
            for amp, _, _, centre, width, wavenumber in MODES
        ]
    )


def true_continuous_eigenvalues():
    """Continuous-time eigenvalues omega_k = g_k + i w_k (one per conjugate pair)."""
    return np.array([growth + 1j * freq for _, growth, freq, *_ in MODES])


def make_field(x, t, noise_std=NOISE_STD, seed=SEED):
    """Return the clean real field and a noisy copy, shape (n_x, n_t)."""
    phi = true_spatial_modes(x)
    temporal = np.exp(np.outer(true_continuous_eigenvalues(), t))
    clean = np.real(phi @ temporal)
    rng = np.random.default_rng(seed)
    noisy = clean + noise_std * rng.standard_normal(clean.shape)
    return clean, noisy


def dmd(X, r):
    """Exact DMD of the snapshot sequence X (space in rows, time in columns).

    Returns the eigenvalues lambda (r,), the exact DMD modes Phi (n, r) and the
    mode amplitudes b (r,) fitted to the first snapshot, so that
    x_k ~ Phi diag(lambda)^k b.
    """
    X = np.asarray(X)
    X1, X2 = X[:, :-1], X[:, 1:]
    U, s, Vh = np.linalg.svd(X1, full_matrices=False)
    r = min(r, int(np.sum(s > s[0] * 1e-13)))
    U_r, s_r, V_r = U[:, :r], s[:r], Vh[:r].conj().T
    A_tilde = U_r.conj().T @ X2 @ V_r / s_r
    eigenvalues, W = np.linalg.eig(A_tilde)
    modes = X2 @ V_r / s_r @ W
    amplitudes = np.linalg.lstsq(modes, X[:, 0], rcond=None)[0]
    return eigenvalues, modes, amplitudes


def dmd_forward_backward(X, r):
    """Eigenvalues of forward-backward DMD (Dawson et al. 2016).

    Noise shrinks the eigenvalues of both the forward operator F and the operator
    B that steps backward, so (F B^-1)^(1/2) cancels the bias. A square root has
    two signs; the one closer to the forward eigenvalue is taken.
    """
    U = np.linalg.svd(X[:, :-1], full_matrices=False)[0][:, :r]
    P1, P2 = U.T @ X[:, :-1], U.T @ X[:, 1:]
    forward = P2 @ np.linalg.pinv(P1)
    backward = P1 @ np.linalg.pinv(P2)
    values = np.linalg.eigvals(forward)
    roots = np.sqrt(np.linalg.eigvals(forward @ np.linalg.inv(backward)) + 0j)
    candidates = np.concatenate([roots, -roots])
    return candidates[match_eigenvalues(candidates, values)]


def dmd_total_least_squares(X, r):
    """Eigenvalues of total-least-squares DMD (Hemati et al. 2017).

    Both snapshot matrices are projected on the r leading right singular vectors
    of the stacked data [X1; X2] before the exact DMD, which treats the noise in
    X1 and X2 alike.
    """
    X1, X2 = X[:, :-1], X[:, 1:]
    V = np.linalg.svd(np.vstack([X1, X2]), full_matrices=False)[2][:r].T
    Y1, Y2 = X1 @ V, X2 @ V
    U, s, Wh = np.linalg.svd(Y1, full_matrices=False)
    return np.linalg.eigvals(U[:, :r].T @ Y2 @ Wh[:r].T / s[:r])


def growth_rate_bias(levels=NOISE_LEVELS, draws=N_NOISE_DRAWS, target=2):
    """Mean estimated growth rate of packet ``target`` for three DMD variants."""
    x = np.linspace(X_MIN, X_MAX, N_X)
    t = DT * np.arange(N_TRAIN)
    lam = np.exp(true_continuous_eigenvalues()[target] * DT)
    methods = (lambda X, r: dmd(X, r)[0], dmd_forward_backward, dmd_total_least_squares)
    rates = np.zeros((len(methods), len(levels), draws))
    for i, level in enumerate(levels):
        for k in range(draws):
            data = make_field(x, t, level, seed=100 + k)[1]
            for m, method in enumerate(methods):
                values = method(data, RANK)
                best = values[match_eigenvalues(values, [lam])[0]]
                rates[m, i, k] = np.log(best).real / DT
    return rates.mean(axis=2)


def apparent_frequencies(spacings=SPACINGS):
    """Largest and other |frequencies| found from clean data at each spacing."""
    x = np.linspace(X_MIN, X_MAX, N_X)
    out = []
    for dt in spacings:
        clean, _ = make_field(x, dt * np.arange(40), noise_std=0.0)
        values, modes, _ = dmd(clean, RANK)
        # The packet at x = 4 m, frequency 8 rad/s, is recognised by its place.
        at = np.argmin(np.abs(x - MODES[2][3]))
        share = np.abs(modes[at]) / np.linalg.norm(modes, axis=0)
        out.append(np.abs(np.angle(values[np.argmax(share)])) / dt)
    return np.array(out)


def plot_pitfalls():
    """Noise bias of the growth rate, and aliasing of the frequency."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 5), layout="constrained")
    names = ("exact DMD", "forward-backward", "total least squares")
    styles = ((C.red, "o-"), (C.orange, "s-"), (C.aqua, "^--"))
    for rates, name, (color, style) in zip(
        growth_rate_bias(), names, styles, strict=True
    ):
        left.plot(NOISE_LEVELS, rates, style, color=color, label=name)
    truth = MODES[2][1]
    left.axhline(truth, color=C.blue, lw=1.5, label=f"true: {truth:+g} (growing)")
    left.set(
        xlabel="noise level (largest packet amplitude is 1)",
        ylabel="growth rate of the 8 rad/s packet  [1/s]",
        title="Noise turns growth into decay",
    )
    left.legend(loc="lower left")

    fine = np.linspace(SPACINGS[0], SPACINGS[-1], 2000)
    right.plot(fine, np.minimum(np.pi / fine, 14), color=C.gray, ls="--")
    right.text(0.33, 11.0, r"highest visible: $\pi/\Delta t$", color=C.gray)
    right.axhline(MODES[2][2], color=C.blue, lw=1.5)
    right.text(1.5, 8.2, "true: 8 rad/s", color=C.blue, ha="right", va="bottom")
    right.plot(SPACINGS, apparent_frequencies(), "o", color=C.red, ms=5)
    right.set(
        ylim=(0, 14),
        xlabel=r"time between snapshots $\Delta t$  [s]",
        ylabel="frequency DMD reports  [rad/s]",
        title=r"Beyond $\Delta t = \pi/8 = 0.39$ s it is wrong",
    )
    return fig


def dmd_predict(eigenvalues, modes, amplitudes, n_steps):
    """Evaluate x_k = Phi diag(lambda)^k b for k = 0 ... n_steps - 1."""
    powers = eigenvalues[:, None] ** np.arange(n_steps)[None, :]
    return modes @ (amplitudes[:, None] * powers)


def match_eigenvalues(estimated, true):
    """For each true eigenvalue, return the index of the closest estimate."""
    return np.array([np.argmin(np.abs(estimated - value)) for value in true])


def relative_error(prediction, reference):
    """Relative L2 error per snapshot (column)."""
    return np.linalg.norm(prediction - reference, axis=0) / np.linalg.norm(
        reference, axis=0
    )


def make_figure(x, t, clean, noisy, singular_values, eigs, modes, amps):
    lam_true = np.exp(true_continuous_eigenvalues() * DT)
    omega_true = true_continuous_eigenvalues()
    t_train_end = t[N_TRAIN - 1]
    prediction = np.real(dmd_predict(eigs, modes, amps, t.size))
    error = relative_error(prediction, clean)
    packet_colors = (C.blue, C.orange, C.aqua)
    matched = match_eigenvalues(eigs, lam_true)

    fig, axes = plt.subplots(2, 3, figsize=(15, 9), layout="constrained")
    ax = axes[0, 0]
    limit = np.abs(noisy).max()
    shown = np.hstack([noisy[:, :N_TRAIN], prediction[:, N_TRAIN:]])
    mesh = ax.pcolormesh(
        t, x, shown, cmap="RdBu_r", vmin=-limit, vmax=limit, rasterized=True
    )
    ax.axvline(t_train_end, color=C.ink, lw=1.5)
    ax.text(t_train_end * 0.5, 8.7, "noisy data", ha="center")
    ax.text(t_train_end * 1.5, 8.7, "DMD forecast", ha="center")
    ax.set(xlabel="$t$  [s]", ylabel="$x$  [m]", title="Three packets (synthetic)")
    ax.grid(False)
    fig.colorbar(mesh, ax=ax, label="$u$")

    ax = axes[0, 1]
    index = np.arange(1, singular_values.size + 1)
    ax.semilogy(index, singular_values / singular_values[0], "o", color=C.blue)
    ax.axvline(RANK + 0.5, color=C.gray, ls="--", lw=1.5)
    ax.text(RANK + 1.2, 0.6, f"keep {RANK}")
    ax.set(
        xlim=(0, 30),
        ylim=(5e-3, 2),
        xlabel="index $j$",
        ylabel=r"$\sigma_j / \sigma_1$",
        title="Six singular values stand above the noise",
    )

    ax = axes[0, 2]
    angle = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(angle), np.sin(angle), color=C.light, zorder=1)
    lam_all = np.concatenate([lam_true, lam_true.conj()])
    ax.plot(eigs.real, eigs.imag, "o", mfc="none", color=C.orange, ms=13, label="DMD")
    ax.plot(lam_all.real, lam_all.imag, "x", color=C.blue, ms=9, mew=2, label="true")
    ax.set(
        xlim=(-1.15, 1.15),
        ylim=(-1.15, 1.15),
        aspect="equal",
        xlabel=r"$\mathrm{Re}\,\lambda$",
        ylabel=r"$\mathrm{Im}\,\lambda$",
        title="Eigenvalues near the unit circle",
    )
    ax.legend(loc="center left")

    ax = axes[1, 0]
    for k, j in enumerate(matched):
        omega = np.log(eigs[j]) / DT
        ax.plot(omega.imag, omega.real, "o", mfc="none", color=C.orange, ms=13)
        ax.plot(omega_true[k].imag, omega_true[k].real, "x", color=C.blue, ms=9, mew=2)
        ax.annotate(
            f"DMD {omega.real:+.3f}\ntrue {omega_true[k].real:+.3f}",
            (omega.imag, omega.real),
            (0, -44 if omega.real < -0.1 else 14),
            textcoords="offset points",
            ha="center",
        )
    ax.axhline(0, color=C.gray, lw=1)
    ax.set(
        xlim=(0, 10),
        ylim=(-0.35, 0.15),
        xlabel=r"frequency $\mathrm{Im}\,\omega$  [rad/s]",
        ylabel=r"growth rate $\mathrm{Re}\,\omega$  [1/s]",
        title="Frequencies are easier than growth rates",
    )

    ax = axes[1, 1]
    phi_true = true_spatial_modes(x)
    for k, j in enumerate(matched):
        exact_shape = np.abs(phi_true[:, k]) / np.abs(phi_true[:, k]).max()
        shape = np.abs(modes[:, j]) / np.abs(modes[:, j]).max()
        name = f"{omega_true[k].imag:g} rad/s"
        ax.plot(x, shape, color=packet_colors[k], lw=3, label=name)
        ax.plot(x, exact_shape, "--", color=C.ink, lw=1.2)
    ax.set(
        ylim=(0, 1.3),
        xlabel="$x$  [m]",
        ylabel=r"$|\phi_k(x)|$ / maximum",
        title="Mode shapes (dashed: true)",
    )
    ax.legend(loc="upper center", ncols=3, columnspacing=1.0)

    ax = axes[1, 2]
    ax.axvspan(0, t_train_end, color=C.light, alpha=0.5, lw=0)
    ax.semilogy(t, relative_error(noisy, clean), color=C.gray, lw=1, label="noisy data")
    ax.semilogy(t, error, color=C.orange, label="DMD")
    ax.text(t_train_end * 0.5, 1.4, "training", ha="center")
    ax.text(t_train_end * 1.5, 1.4, "forecast", ha="center")
    ax.set(
        ylim=(1e-3, 3),
        xlabel="$t$  [s]",
        ylabel="relative error",
        title="The error grows after the training",
    )
    ax.legend(loc="lower right")
    return fig, error


def parse_args(argv=None):
    parser = create_parser(__doc__)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    use_note_style()
    x = np.linspace(X_MIN, X_MAX, N_X)
    t = DT * np.arange(N_TOTAL)
    clean, noisy = make_field(x, t)
    train = noisy[:, :N_TRAIN]
    singular_values = np.linalg.svd(train[:, :-1], compute_uv=False)
    eigs, modes, amps = dmd(train, RANK)

    fig, error = make_figure(x, t, clean, noisy, singular_values, eigs, modes, amps)
    omega = np.log(eigs) / DT
    order = np.argsort(-omega.imag)
    print("continuous-time DMD eigenvalues omega = ln(lambda)/dt:")
    for value in omega[order]:
        print(f"  {value.real:+.4f} {value.imag:+.4f}i")
    print(f"mean relative error, training window: {error[:N_TRAIN].mean():.4f}")
    print(f"relative error at t = {DT * (N_TOTAL - 1):.2f} s: {error[-1]:.4f}")

    print("mean growth rate of the 8 rad/s packet (true +0.05) against noise level:")
    for level, *rates in zip(NOISE_LEVELS, *growth_rate_bias()):
        print(
            f"  noise {level:.2f}: exact {rates[0]:+.3f},"
            f" forward-backward {rates[1]:+.3f}, total least squares {rates[2]:+.3f}"
        )

    finish_figures(
        {"dynamic_mode_decomposition.png": fig, "dmd_pitfalls.png": plot_pitfalls()},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
