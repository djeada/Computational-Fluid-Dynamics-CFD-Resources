"""Thermodynamics of a flowing gas: energy split, compression and specific heats.

The figures show how the total enthalpy of an air stream divides into thermal and
kinetic energy, an ideal and a real compressor on a temperature-entropy diagram,
and how the specific heat of air departs from a constant as the molecules begin
to vibrate.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats of air near room temperature [-]
R = 287.0  # gas constant of air [J/(kg K)]
CP = GAMMA * R / (GAMMA - 1)  # specific heat at constant pressure [J/(kg K)]
VIBRATION = {"N2": 3371.0, "O2": 2256.0}  # characteristic temperatures [K]
AIR = {"N2": 0.79, "O2": 0.21}  # mole fractions
T_INLET = 288.15  # compressor inlet temperature [K]
PRESSURE_RATIO = 10.0  # compressor pressure ratio [-]
T_REAL = 600.0  # measured exit temperature of the real compressor [K]


def vibrational_cv(temperature, theta):
    """c_v/R of a harmonic oscillator with characteristic temperature theta."""
    x = theta / np.asarray(temperature, dtype=float)
    return x**2 * np.exp(-x) / (1 - np.exp(-x)) ** 2


def cp_over_r(temperature, composition=None):
    """c_p/R of a diatomic mixture: translation, rotation, flow work, vibration."""
    composition = AIR if composition is None else composition
    parts = (
        x * vibrational_cv(temperature, VIBRATION[gas])
        for gas, x in composition.items()
    )
    return 3.5 + sum(parts)


def gamma_of(temperature, composition=None):
    """Ratio of specific heats of a thermally perfect diatomic mixture."""
    cp = cp_over_r(temperature, composition)
    return cp / (cp - 1)


def isentropic_temperature(start, pressure_ratio, constant=True):
    """Temperature after an isentropic pressure change, for constant or real c_p."""
    if constant:
        return start * pressure_ratio ** ((GAMMA - 1) / GAMMA)

    def mismatch(end):
        area = quad(lambda t: cp_over_r(t) / t, start, end)[0]
        return area - np.log(pressure_ratio)

    return brentq(mismatch, 0.2 * start, 20 * start)


def entropy(temperature, pressure_ratio):
    """Entropy above the inlet state (T_INLET, p1) in J/(kg K)."""
    return CP * np.log(temperature / T_INLET) - R * np.log(pressure_ratio)


def plot_energy_split():
    """Thermal and kinetic share of the total enthalpy against Mach number."""
    mach = np.linspace(0, 5, 400)
    thermal = 1 / (1 + 0.5 * (GAMMA - 1) * mach**2)
    fig, ax = plt.subplots(figsize=(8, 4.4))
    ax.fill_between(mach, 0, thermal, color=C.blue, alpha=0.75, lw=0)
    ax.fill_between(mach, thermal, 1, color=C.orange, alpha=0.75, lw=0)
    ax.plot(mach, thermal, color="white", lw=2)
    ax.text(0.35, 0.4, r"thermal, $c_p T$", color="white", size=15)
    ax.text(2.9, 0.68, r"kinetic, $V^2/2$", color="white", size=15)
    half = np.sqrt(2 / (GAMMA - 1))
    ax.plot(half, 0.5, "o", color=C.ink, ms=8)
    ax.text(half + 0.1, 0.51, f"equal at M = {half:.2f}", color=C.ink)
    ax.set(
        xlabel="Mach number M",
        ylabel=r"share of the total enthalpy $h_0$",
        xlim=(0, 5),
        ylim=(0, 1),
        title="Fast air pays for its speed with its temperature",
    )
    ax.grid(False)
    return fig


def plot_compressor():
    """Ideal and real compression between the same two pressures."""
    temperature = np.linspace(250, 680, 200)
    ideal = isentropic_temperature(T_INLET, PRESSURE_RATIO)
    real = entropy(T_REAL, PRESSURE_RATIO)
    fig, ax = plt.subplots(figsize=(8, 5))
    for ratio, name, where in ((1, "p = 101 kPa", 400), (10, "p = 1013 kPa", 632)):
        ax.plot(entropy(temperature, ratio), temperature, color=C.gray, lw=1.5)
        ax.text(entropy(where, ratio) + 12, where - 8, name, color=C.gray)
    ax.plot([0, 0], [T_INLET, ideal], color=C.blue, lw=3, label="ideal: isentropic")
    ax.plot(
        [0, real], [T_INLET, T_REAL], "--", color=C.orange, lw=2.5,
        label="real: only the end points are known",
    )  # fmt: skip
    for s, t, name, dx, dy in (
        (0, T_INLET, f"1: {T_INLET:.0f} K", -100, 8),
        (0, ideal, f"2s: {ideal:.0f} K", -118, 0),
        (real, T_REAL, f"2: {T_REAL:.0f} K", 12, -12),
    ):
        ax.plot(s, t, "o", color=C.ink, ms=8, zorder=5)
        ax.text(s + dx, t + dy, name)
    ax.set(
        xlabel=r"entropy $s - s_1$ [J/(kg K)]",
        ylabel="temperature T [K]",
        xlim=(-250, 480),
        ylim=(240, 690),
        title="A real compressor needs more work and heats the air more",
    )
    ax.legend(loc="lower right", fontsize=11)
    return fig


def plot_specific_heats():
    """Specific heat and gamma of air from the harmonic-oscillator model."""
    temperature = np.linspace(150, 2000, 400)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True)
    left.plot(
        temperature, R * cp_over_r(temperature), color=C.blue, label="with vibration"
    )
    left.axhline(CP, color=C.orange, ls="--", label="constant, 1004.5")
    right.plot(temperature, gamma_of(temperature), color=C.blue)
    right.axhline(GAMMA, color=C.orange, ls="--")
    left.set(ylabel=r"$c_p$ [J/(kg K)]", ylim=(950, 1320), title="Hot air stores more")
    right.set(ylabel=r"$\gamma = c_p/c_v$", ylim=(1.27, 1.42), title="Its gamma falls")
    left.legend(loc="upper left", fontsize=11)
    for ax in (left, right):
        ax.set(xlabel="temperature T [K]", xlim=(150, 2000))
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for constant, name in ((True, "constant c_p"), (False, "vibrating molecules")):
        end = isentropic_temperature(T_INLET, PRESSURE_RATIO, constant)
        print(f"isentropic compression 10:1, {name}: T2s = {end:.1f} K")
    for temperature in (300, 600, 1000, 1500):
        rise = 100 * (cp_over_r(temperature) / 3.5 - 1)
        print(f"T = {temperature} K: c_p {rise:.1f}% above 3.5 R")
    figures = {
        "energy_split.png": plot_energy_split(),
        "compressor_ts.png": plot_compressor(),
        "specific_heats.png": plot_specific_heats(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
