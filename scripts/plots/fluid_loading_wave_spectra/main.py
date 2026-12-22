"""Pierson-Moskowitz and JONSWAP wave spectra and a random-phase sea surface.

Evaluates the two-parameter Pierson-Moskowitz spectrum in terms of the
significant wave height H_s and peak period T_p, and the JONSWAP spectrum for
several peak-enhancement factors gamma, each normalised so that its zeroth
moment equals H_s^2 / 16. It prints the spectral moments, the mean
zero-crossing period and the normalising factor, and synthesises a seeded
random-phase time series of the surface elevation from the JONSWAP spectrum.
A second figure counts the waves of a dozen synthetic three-hour storms and
compares their heights with the Rayleigh distribution.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

HS = 4.0  # significant wave height (m)
TP = 9.0  # peak period (s)
GAMMAS = (1.0, 3.3, 7.0)  # JONSWAP peak-enhancement factors (gamma = 1 is PM)
SIGMA_LOW, SIGMA_HIGH = 0.07, 0.09  # JONSWAP peak widths below/above omega_p
OMEGA_MAX = 40.0  # upper integration limit (rad/s); keeps the m_2 tail below 0.1%
N_OMEGA = 40000  # frequency points for the moments
N_COMPONENTS = 400  # harmonic components in the synthesised record
DURATION = 1200.0  # length of the synthesised record (s)
SEED = 4
STORM = 3 * 3600.0  # length of a storm in the wave-height statistics (s)
N_STORMS = 12  # independent synthetic storms


def pierson_moskowitz(omega, hs=HS, tp=TP):
    """S(omega) = (5/16) H_s^2 w_p^4 w^-5 exp(-1.25 (w_p/w)^4) in m^2 s/rad."""
    omega = np.asarray(omega, dtype=float)
    wp = 2.0 * np.pi / tp
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        s = 5.0 / 16.0 * hs**2 * wp**4 * omega**-5 * np.exp(-1.25 * (wp / omega) ** 4)
    return np.where(omega > 0, s, 0.0)


def peak_enhancement(omega, gamma, tp=TP):
    """JONSWAP factor gamma^exp(-(w - w_p)^2 / (2 sigma^2 w_p^2))."""
    wp = 2.0 * np.pi / tp
    sigma = np.where(omega <= wp, SIGMA_LOW, SIGMA_HIGH)
    return gamma ** np.exp(-((omega - wp) ** 2) / (2.0 * sigma**2 * wp**2))


def spectral_moment(omega, s, n):
    """m_n = integral of omega^n S(omega) d omega (trapezoidal rule)."""
    return np.trapezoid(omega**n * s, omega)


def jonswap(omega, gamma, hs=HS, tp=TP):
    """JONSWAP spectrum normalised so that m_0 = H_s^2 / 16.

    Returns (S(omega), A_gamma), where A_gamma is the factor applied to the
    PM spectrum times the peak enhancement to restore the target m_0.
    """
    grid = np.linspace(1e-3, OMEGA_MAX, N_OMEGA)
    raw = pierson_moskowitz(grid, hs, tp) * peak_enhancement(grid, gamma, tp)
    a_gamma = hs**2 / 16.0 / spectral_moment(grid, raw, 0)
    s = a_gamma * pierson_moskowitz(omega, hs, tp) * peak_enhancement(omega, gamma, tp)
    return s, a_gamma


def random_sea(
    gamma, duration=DURATION, n_comp=N_COMPONENTS, seed=SEED, dt=0.25, hs=HS, tp=TP
):
    """Surface elevation eta(t) = sum a_i cos(w_i t + phi_i), a_i = sqrt(2 S dw).

    Each of n_comp equal bins contributes one frequency drawn at random inside
    it, with a random phase. Frequencies on an equally spaced grid would make
    the record repeat after 2 pi / dw.
    """
    rng = np.random.default_rng(seed)
    wp = 2.0 * np.pi / tp
    edges = np.linspace(0.3 * wp, 4.3 * wp, n_comp + 1)
    d_omega = edges[1] - edges[0]
    omega = edges[:-1] + d_omega * rng.uniform(0.0, 1.0, n_comp)
    s, _ = jonswap(omega, gamma, hs, tp)
    amp = np.sqrt(2.0 * s * d_omega)
    phase = rng.uniform(0.0, 2.0 * np.pi, n_comp)
    t = np.arange(0.0, duration, dt)
    eta = np.zeros_like(t)
    for a, w, p in zip(amp, omega, phase):
        eta += a * np.cos(w * t + p)
    return t, eta


def wave_heights(eta):
    """Crest-to-trough heights between successive upward zero crossings (m)."""
    up = np.flatnonzero((eta[:-1] < 0) & (eta[1:] >= 0)) + 1
    crest = np.maximum.reduceat(eta, up)[:-1]
    trough = np.minimum.reduceat(eta, up)[:-1]
    return crest - trough


def rayleigh_exceedance(height, hs=HS):
    """Share of waves higher than ``height`` in a narrow-band sea."""
    return np.exp(-2.0 * (np.asarray(height) / hs) ** 2)


def largest_wave(n_waves, hs=HS):
    """Most probable height of the largest of n_waves Rayleigh waves (m)."""
    return hs * np.sqrt(0.5 * np.log(n_waves))


def storm_heights(gamma=3.3, n_storms=N_STORMS):
    """Wave heights of independent synthetic storms, one array per storm."""
    return [
        wave_heights(random_sea(gamma, STORM, 500, seed=100 + i, dt=0.5)[1])
        for i in range(n_storms)
    ]


def make_figure(omega, spectra, t, eta, hs_sample):
    """Spectra of equal significant height, and five minutes of a synthetic sea."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8), width_ratios=(1, 1.3))
    ax = axes[0]
    for (gamma, s), color in zip(spectra.items(), (C.blue, C.orange, C.aqua)):
        label = f"$\\gamma$ = {gamma:g}" + (", fully grown" if gamma == 1 else "")
        ax.plot(omega, s, color=color, label=label)
    ax.set(xlim=(0, 2), ylim=(0, 7), xlabel="angular frequency [rad/s]")
    ax.set(ylabel="$S$ [m$^2$ s]", title="Three seas with waves of 4 m")
    ax.legend()

    ax = axes[1]
    window = t <= 300.0
    ax.plot(t[window], eta[window], color=C.blue, lw=1.2)
    ax.axhline(HS / 2, color=C.gray, ls="--", lw=1.3)
    ax.axhline(-HS / 2, color=C.gray, ls="--", lw=1.3)
    ax.text(298, HS / 2 + 0.12, "$H_s/2$", color=C.gray, ha="right")
    ax.set(xlim=(0, 300), ylim=(-3.6, 3.6), xlabel="time [s]")
    ax.set(ylabel="surface elevation [m]")
    ax.set_title("Five minutes of the sea with $\\gamma$ = 3.3 (synthetic)")
    fig.tight_layout()
    return fig


def make_height_figure(storms):
    """Distribution of the wave heights, and the largest wave of each storm."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    ax = axes[0]
    heights = np.sort(np.concatenate(storms))[::-1]
    share = np.arange(1, heights.size + 1) / heights.size
    h = np.linspace(0, 9, 200)
    ax.semilogy(h, rayleigh_exceedance(h), color=C.orange, label="Rayleigh")
    ax.semilogy(heights, share, ".", ms=4, color=C.blue, label="counted waves")
    ax.axvline(HS, color=C.gray, ls="--", lw=1.3)
    ax.text(HS + 0.1, 3e-4, "$H_s$", color=C.gray)
    ax.set(xlim=(0, 9), ylim=(5e-5, 1.3), xlabel="wave height [m]")
    ax.set(ylabel="share of waves that are higher")
    ax.set_title("One wave in nine exceeds $H_s$")
    ax.legend(loc="lower left")

    ax = axes[1]
    largest = [s.max() for s in storms]
    expected = largest_wave(np.mean([s.size for s in storms]))
    ax.bar(np.arange(1, len(storms) + 1), largest, color=C.blue, width=0.65)
    ax.axhline(expected, color=C.orange)
    ax.text(0.4, 8.6, f"Rayleigh, most probable: {expected:.1f} m")
    ax.axhline(HS, color=C.gray, ls="--", lw=1.3)
    ax.set(xlim=(0.3, len(storms) + 0.7), ylim=(0, 10), xlabel="synthetic storm")
    ax.set(ylabel="largest wave [m]", title="The largest wave of three hours")
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    omega = np.linspace(1e-3, OMEGA_MAX, N_OMEGA)
    spectra = {}
    for gamma in GAMMAS:
        s, a_gamma = jonswap(omega, gamma)
        spectra[gamma] = s
        m0, m1, m2 = (spectral_moment(omega, s, n) for n in (0, 1, 2))
        print(
            f"gamma = {gamma:3.1f}: A_gamma = {a_gamma:.4f} "
            f"(1 - 0.287 ln gamma = {1 - 0.287 * np.log(gamma):.4f}), "
            f"4 sqrt(m0) = {4 * np.sqrt(m0):.3f} m, T_m01 = {2 * np.pi * m0 / m1:.2f} s, "
            f"T_z = {2 * np.pi * np.sqrt(m0 / m2):.2f} s, peak S = {s.max():.3f} m^2 s"
        )
    t, eta = random_sea(3.3)
    hs_sample = 4.0 * eta.std()
    print(f"synthesised {DURATION:.0f} s record: 4 std(eta) = {hs_sample:.3f} m")

    storms = storm_heights()
    counts = np.array([h.size for h in storms])
    largest = np.array([h.max() for h in storms])
    everything = np.concatenate(storms)
    print(
        f"{N_STORMS} storms of 3 h: {counts.mean():.0f} waves each, "
        f"{100 * np.mean(everything > HS):.1f}% above H_s (Rayleigh "
        f"{100 * rayleigh_exceedance(HS):.1f}%), largest {largest.min():.1f} to "
        f"{largest.max():.1f} m, mean {largest.mean():.2f} m "
        f"(Rayleigh {largest_wave(counts.mean()):.2f} m)"
    )

    use_note_style()
    finish_figures(
        {
            "fluid_loading_wave_spectra.png": make_figure(
                omega, spectra, t, eta, hs_sample
            ),
            "wave_heights.png": make_height_figure(storms),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
