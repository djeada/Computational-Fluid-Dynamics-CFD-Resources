"""Reynolds decomposition of a synthetic turbulent signal, and how its mean converges.

Two correlated velocity components with a prescribed variance, correlation and integral
time scale are generated, split into mean and fluctuation, and averaged over records of
growing length. Because the statistics are prescribed, every estimate can be compared
with the exact answer.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter, welch

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

MEAN_VELOCITY = 12.0  # m/s
U_RMS = 0.9  # m/s
V_RMS = 0.5  # m/s
CORRELATION = -0.4  # <u'v'> / (u_rms v_rms), a typical value in a shear layer
TIME_SCALE = 8e-3  # integral time scale [s]
TIME_STEP = 4e-4  # s, 20 samples per integral time scale
DURATION = 0.4  # s, 50 integral time scales
SEED = 3


def correlated_noise(shape, rng, time_scale=TIME_SCALE, dt=TIME_STEP):
    """Gaussian noise of unit variance whose autocorrelation is exp(-|s| / time_scale).

    Each sample keeps a fraction a = exp(-dt / time_scale) of the previous one, which
    reproduces the exponential exactly at the sampling times. Time runs along the last axis.
    """
    a = np.exp(-dt / time_scale)
    noise = rng.standard_normal(shape) * np.sqrt(1 - a**2)
    noise[..., 0] /= np.sqrt(1 - a**2)  # start in the stationary state
    return lfilter([1.0], [1.0, -a], noise, axis=-1)


def synthetic_signal(seed=SEED, duration=DURATION):
    """Return time and the two velocity components u(t), v(t) [m/s]."""
    n = round(duration / TIME_STEP) + 1
    first, second = correlated_noise((2, n), np.random.default_rng(seed))
    u = MEAN_VELOCITY + U_RMS * first
    v = V_RMS * (CORRELATION * first + np.sqrt(1 - CORRELATION**2) * second)
    return TIME_STEP * np.arange(n), u, v


def reynolds_decomposition(velocity):
    """Split a signal into its time mean and fluctuation."""
    mean = np.mean(velocity)
    return mean, velocity - mean


def turbulence_statistics(mean, fluctuation):
    """Return <u'^2>, u_rms, the one-component energy <u'^2>/2 and u_rms / u_bar."""
    variance = np.mean(fluctuation**2)
    u_rms = np.sqrt(variance)
    return variance, u_rms, 0.5 * variance, u_rms / mean


def mean_error(duration, u_rms=U_RMS, time_scale=TIME_SCALE):
    """Standard deviation of the mean of a record with exponential autocorrelation.

    Exact form of sigma^2 (2 T_int / T); the bracket tends to 1 for long records.
    """
    x = np.asarray(duration) / time_scale
    return u_rms * np.sqrt(2 / x * (1 + np.expm1(-x) / x))


def plot_decomposition(time, u, v):
    """Signal, fluctuation, squared fluctuation and the quadrants of (u', v')."""
    mean, fluctuation = reynolds_decomposition(u)
    _, v_fluctuation = reynolds_decomposition(v)
    variance = turbulence_statistics(mean, fluctuation)[0]
    ms = 1e3 * time
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.4))
    ax = axs[0, 0]
    ax.plot(ms, u, color=C.blue, lw=1)
    ax.axhline(mean, color=C.orange, ls="--")
    ax.set(ylabel=r"$u$ [m/s]", title=f"Signal, with mean {mean:.2f} m/s")
    ax = axs[0, 1]
    ax.plot(ms, fluctuation, color=C.blue, lw=1)
    ax.axhline(0, color=C.orange, ls="--")
    ax.set(ylabel=r"$u'$ [m/s]", title="Fluctuation, with mean zero")
    ax = axs[1, 0]
    ax.plot(ms, fluctuation**2, color=C.blue, lw=1)
    ax.axhline(variance, color=C.orange, ls="--")
    ax.set(
        ylabel=r"$u'^2$ [m$^2$/s$^2$]",
        title=rf"Its square, with mean {variance:.2f} m$^2$/s$^2$",
    )
    for ax in (axs[0, 0], axs[0, 1], axs[1, 0]):
        ax.set(xlabel="time [ms]", xlim=(0, ms[-1]))
    ax = axs[1, 1]
    downward = fluctuation * v_fluctuation < 0  # Q2 and Q4 carry momentum to the wall
    ax.plot(fluctuation[downward], v_fluctuation[downward], ".", color=C.blue, ms=4)
    ax.plot(fluctuation[~downward], v_fluctuation[~downward], ".", color=C.gray, ms=4)
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.axvline(0, color=C.gray, lw=0.8)
    share = 100 * np.mean(downward)
    ax.text(-2.9, 1.65, "Q2 ejection", color=C.blue)
    ax.text(2.9, -1.8, "Q4 sweep", color=C.blue, ha="right")
    ax.set(
        xlabel=r"$u'$ [m/s]",
        ylabel=r"$v'$ [m/s]",
        xlim=(-3, 3),
        ylim=(-2, 2),
        title=f"{share:.0f}% of samples in Q2 or Q4",
    )
    fig.suptitle("Synthetic signal with prescribed statistics", color=C.gray, size=11)
    fig.tight_layout()
    return fig


def plot_averaging(seed=SEED, records=400, duration=8.0):
    """Running means of a few records, and the error of many against theory."""
    n = round(duration / TIME_STEP)
    noise = correlated_noise((records, n), np.random.default_rng(seed))
    count = np.arange(1, n + 1)
    pick = np.unique(np.geomspace(10, n, 40).astype(int)) - 1
    running = (U_RMS * np.cumsum(noise, axis=1) / count)[:, pick]
    length = count[pick] * TIME_STEP
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    band = 1.96 * mean_error(length)
    left.fill_between(length, -band, band, color=C.light, alpha=0.6, lw=0)
    for record, color in zip(running, (C.blue, C.orange, C.aqua, C.violet)):
        left.semilogx(length, record, color=color, lw=1.6)
    left.text(1.1, 0.45, "95% band", color=C.gray)
    left.set(
        xlabel="averaging time $T$ [s]",
        ylabel="error of the mean [m/s]",
        title="Four records settle slowly",
        xlim=(length[0], length[-1]),
    )
    right.loglog(
        length, np.sqrt(np.mean(running**2, axis=0)), "o", color=C.blue, ms=5,
        mfc="white", label=f"{records} synthetic records",
    )  # fmt: skip
    right.loglog(length, mean_error(length), color=C.blue, label="theory")
    long = length > 2 * TIME_SCALE
    right.loglog(
        length[long], U_RMS * np.sqrt(2 * TIME_SCALE / length[long]), "--",
        color=C.gray, lw=1.4, label=r"$u_{rms}\sqrt{2\mathcal{T}/T}$",
    )  # fmt: skip
    right.loglog(
        length, U_RMS / np.sqrt(count[pick]), color=C.red,
        label="every sample independent",
    )  # fmt: skip
    right.set(
        xlabel="averaging time $T$ [s]",
        ylabel="rms error of the mean [m/s]",
        title="Correlated samples count less",
        ylim=(4e-3, 2),
    )
    right.legend(fontsize=10, loc="lower left")
    fig.tight_layout()
    return fig


def autocorrelation(fluctuation, n_lags):
    """Estimate of rho(s) for the first n_lags lags."""
    n = len(fluctuation)
    products = [fluctuation[: n - k] @ fluctuation[k:] / (n - k) for k in range(n_lags)]
    return np.array(products) / products[0]


def exact_spectrum(omega):
    """One-sided spectrum of the exponential autocorrelation, in m^2/s per rad."""
    return 2 * U_RMS**2 * TIME_SCALE / np.pi / (1 + (omega * TIME_SCALE) ** 2)


def plot_correlation_spectrum(seed=SEED, duration=20.0):
    """Autocorrelation and spectrum of one long record against the exact curves."""
    _, u, _ = synthetic_signal(seed, duration)
    fluctuation = reynolds_decomposition(u)[1]
    lags = TIME_STEP * np.arange(125)
    rho = autocorrelation(fluctuation, len(lags))
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    exact = np.exp(-lags / TIME_SCALE)
    left.fill_between(1e3 * lags, exact, color=C.blue, alpha=0.12, lw=0)
    left.plot(1e3 * lags, exact, color=C.blue, label=r"exact $e^{-s/\mathcal{T}}$")
    left.plot(
        1e3 * lags[::5], rho[::5], "o", color=C.orange, mfc="white", ms=5,
        label=f"estimated from {duration:.0f} s",
    )  # fmt: skip
    left.plot([0, 8, 8], [1, 1, 0], "--", color=C.gray, lw=1.3)
    left.text(8.7, 0.9, r"same area: width $\mathcal{T}$ = 8 ms", color=C.gray)
    left.set(
        xlabel="time lag $s$ [ms]",
        ylabel=r"autocorrelation $\rho(s)$",
        title="How long the signal remembers",
        xlim=(0, 50),
    )
    left.legend(loc="center right")
    frequency, density = welch(fluctuation, 1 / TIME_STEP, nperseg=2048)
    omega = 2 * np.pi * frequency[1:]
    right.loglog(omega, density[1:] / (2 * np.pi), color=C.orange, lw=1, label="Welch")
    right.loglog(omega, exact_spectrum(omega), color=C.blue, label="exact")
    right.axvline(1 / TIME_SCALE, color=C.gray, lw=1.2, ls="--")
    right.text(115, 2e-6, r"$1/\mathcal{T}$", color=C.gray, ha="right")
    line = np.array([700.0, 5000.0])
    right.loglog(line, 6e-4 * (line / 700) ** (-5 / 3), "--", color=C.gray, lw=1.3)
    right.text(2100, 1.6e-4, r"$\omega^{-5/3}$", color=C.gray)
    right.set(
        xlabel=r"angular frequency $\omega$ [rad/s]",
        ylabel=r"$E(\omega)$ [m$^2$/s]",
        title=r"Flat, then falling like $\omega^{-2}$",
    )
    right.legend(loc="lower left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    time, u, v = synthetic_signal()
    mean, fluctuation = reynolds_decomposition(u)
    variance, u_rms, energy, intensity = turbulence_statistics(mean, fluctuation)
    print(
        f"mean {mean:.3f} m/s, u_rms {u_rms:.3f} m/s, intensity {100 * intensity:.1f}%"
    )
    print(f"<u'^2> {variance:.3f}, <u'^2>/2 {energy:.3f} m^2/s^2")
    print(f"<u'v'> {np.mean(fluctuation * (v - v.mean())):.3f} m^2/s^2")
    figures = {
        "turbulence_plots.png": plot_decomposition(time, u, v),
        "averaging_error.png": plot_averaging(),
        "correlation_and_spectrum.png": plot_correlation_spectrum(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
