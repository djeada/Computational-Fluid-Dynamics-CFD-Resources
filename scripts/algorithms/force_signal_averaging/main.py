"""Put an error bar on the mean of a fluctuating drag signal.

A synthetic drag coefficient with vortex shedding, slow random variation and a
starting transient stands in for the output of a scale-resolving simulation.
Because its true mean is known, the script can count how often three confidence
intervals contain it, and show what an averaging window that starts too early
does to the result.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import lfilter
from scipy.stats import t as student_t

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

SEED = 4
DT = 0.02  # sampling interval [convective time units L/U]
MEAN = 300.0  # true mean drag [counts, 1 count = 0.001 in Cd]
SLOW_STD = 4.0  # standard deviation of the slow variation [counts]
SLOW_TIME = 1.0  # its integral time scale [L/U]
SHEDDING_AMPLITUDE = 5.0  # amplitude of the shedding oscillation [counts]
SHEDDING_FREQUENCY = 0.8  # [U/L]
TRANSIENT = 40.0  # initial excess drag [counts]
TRANSIENT_TIME = 4.0  # decay time of the excess [L/U]
N_BATCHES = 10  # blocks used in the batch-means interval
TARGET = 1.5  # wanted half-width of the 95% interval [counts]
DURATIONS = np.array([10, 20, 40, 80, 160, 320])  # averaging times [L/U]
N_REPEATS = 2000  # signals per averaging time


def drag_signals(duration, repeats, rng, transient=False):
    """Signals of shape (repeats, samples) and their sample times.

    The slow part is a first-order autoregressive process, so its integral time
    scale is known; the shedding part is a sine with a random phase.
    """
    n = round(duration / DT)
    t = DT * np.arange(n)
    decay = np.exp(-DT / SLOW_TIME)
    white = rng.standard_normal((repeats, n)) * np.sqrt(1 - decay**2)
    white[:, 0] = rng.standard_normal(repeats)  # start in the stationary state
    slow = SLOW_STD * lfilter([1.0], [1.0, -decay], white, axis=1)
    phase = rng.uniform(0, 2 * np.pi, (repeats, 1))
    shedding = np.sin(2 * np.pi * SHEDDING_FREQUENCY * t + phase)
    signal = MEAN + slow + SHEDDING_AMPLITUDE * shedding
    if transient:
        signal = signal + TRANSIENT * np.exp(-t / TRANSIENT_TIME)
    return t, signal


def naive_half_width(signal):
    """95% half-width if every sample were independent."""
    return 1.96 * signal.std(axis=-1, ddof=1) / np.sqrt(signal.shape[-1])


def batch_half_width(signal, batches=N_BATCHES):
    """95% half-width from the scatter of the means of consecutive blocks."""
    usable = signal.shape[-1] // batches * batches
    blocks = signal[..., :usable].reshape(*signal.shape[:-1], batches, -1)
    scatter = blocks.mean(axis=-1).std(axis=-1, ddof=1)
    return student_t.ppf(0.975, batches - 1) * scatter / np.sqrt(batches)


def exact_half_width(duration):
    """1.96 sigma sqrt(2 T_int / T), the long-average result, slow part only."""
    return 1.96 * SLOW_STD * np.sqrt(2 * SLOW_TIME / duration)


def coverage_study(durations=DURATIONS, repeats=N_REPEATS, seed=SEED):
    """How often each interval contains the true mean, and its mean half-width."""
    rng = np.random.default_rng(seed)
    rows = []
    for duration in durations:
        signal = drag_signals(duration, repeats, rng)[1]
        error = np.abs(signal.mean(axis=1) - MEAN)
        naive, batch = naive_half_width(signal), batch_half_width(signal)
        rows.append(
            [
                np.mean(error < naive),
                np.mean(error < batch),
                naive.mean(),
                batch.mean(),
                1.96 * np.sqrt(np.mean(error**2)),
            ]
        )
    return np.array(rows)


def running_mean(t, signal, start):
    """Mean over [start, t] for every t after start."""
    keep = t >= start
    values = signal[keep]
    return t[keep], np.cumsum(values) / np.arange(1, values.size + 1)


def plot_signal(t, signal):
    fig, axs = plt.subplots(2, 1, figsize=(12, 7.4), layout="constrained", sharex=True)
    axs[0].plot(t, signal, color=C.gray, lw=0.8)
    axs[0].axhline(MEAN, color=C.ink, ls=":")
    axs[0].axvspan(0, 20, color=C.red, alpha=0.1, lw=0)
    axs[0].text(20.5, 346, "discard the shaded start", color=C.red, va="top")
    axs[0].set(ylabel="drag [counts]", title="Synthetic drag signal with a transient")
    cases = [(0, C.red, "averaged from the start"), (20, C.blue, "averaged from 20")]
    for start, colour, name in cases:
        time, mean = running_mean(t, signal, start)
        axs[1].plot(time[25:], mean[25:], color=colour, label=name)
    axs[1].axhline(MEAN, color=C.ink, ls=":")
    axs[1].fill_between(t, MEAN - TARGET, MEAN + TARGET, color=C.light, alpha=0.7, lw=0)
    axs[1].set(
        ylim=(292, 322),
        xlim=(0, t[-1]),
        xlabel="time $t\\,U/L$",
        ylabel="running mean [counts]",
        title="The transient stays in the average for a long time",
    )
    axs[1].legend(loc="upper right")
    return fig


def plot_coverage(rows):
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), layout="constrained")
    ax = axs[0]
    ax.semilogx(DURATIONS, 100 * rows[:, 1], "o-", color=C.blue, label="ten blocks")
    ax.semilogx(
        DURATIONS, 100 * rows[:, 0], "o-", color=C.red, label="every sample counted"
    )
    ax.axhline(95, color=C.gray, ls=":")
    ax.text(DURATIONS[0], 96, "promised: 95%", color=C.gray, va="bottom")
    ax.set(
        ylim=(0, 108),
        ylabel="intervals that contain the true mean [%]",
        title="Correlated samples are not independent",
    )
    ax.legend(loc="center right")
    ax = axs[1]
    ax.loglog(DURATIONS, rows[:, 4], "o-", color=C.ink, label="actual scatter")
    ax.loglog(DURATIONS, rows[:, 3], "o-", color=C.blue, label="ten blocks")
    ax.loglog(DURATIONS, rows[:, 2], "o-", color=C.red, label="every sample counted")
    ax.axhline(TARGET, color=C.gray, ls=":")
    ax.text(DURATIONS[-1], TARGET * 1.06, f"target {TARGET}", color=C.gray, ha="right")
    ax.set(
        ylabel="95% half-width [counts]",
        title="Halving the error bar costs four times the time",
        ylim=(0.05, 12),
    )
    ax.set_yticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    ax.legend(loc="lower left")
    for ax in axs:
        ax.set_xticks(DURATIONS, [str(d) for d in DURATIONS])
        ax.minorticks_off()
        ax.set_xlabel("averaging time $T\\,U/L$")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    rows = coverage_study()
    print("time   coverage naive, blocks   half-width naive, blocks, actual, formula")
    for duration, row in zip(DURATIONS, rows):
        print(
            f"{duration:4d}   {row[0]:6.1%} {row[1]:6.1%}   "
            f"{row[2]:6.2f} {row[3]:6.2f} {row[4]:6.2f} {exact_half_width(duration):6.2f}"
        )
    t, signals = drag_signals(100.0, 1, np.random.default_rng(SEED), transient=True)
    signal = signals[0]
    for start in (0, 20):
        kept = signal[t >= start]
        print(
            f"averaged from {start:2d} to 100: {kept.mean():.2f} "
            f"+- {batch_half_width(kept):.2f} counts"
        )
    use_note_style()
    figures = {
        "drag_signal.png": plot_signal(t, signal),
        "confidence_intervals.png": plot_coverage(rows),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
