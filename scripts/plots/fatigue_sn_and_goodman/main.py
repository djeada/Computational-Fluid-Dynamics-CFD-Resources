"""High-cycle fatigue of a steel shaft: S-N curve, mean stress, Miner's rule, crack growth.

The first figure shows the stress-life line between 10^3 and 10^6 cycles for a
polished specimen and for the machined shaft after the Marin factors, and the Haigh
diagram with the Goodman, Gerber, Soderberg and yield lines. The second applies
rainflow counting (ASTM E1049) to a seeded random stress history, converts every
cycle to an equivalent fully reversed amplitude with the Goodman relation and sums
the damage with the Palmgren-Miner rule. The third integrates the Paris law.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

MPA = 1.0e6
S_UT = 600.0 * MPA  # ultimate tensile strength (Pa)
S_Y = 450.0 * MPA  # yield strength (Pa)
DIAMETER = 0.030  # shaft diameter for the size factor (m)
SURFACE_A, SURFACE_B = 4.51, -0.265  # Marin surface factor for machined steel (MPa)
K_RELIABILITY = 0.897  # 90% reliability factor
N_LOW, N_KNEE = 1.0e3, 1.0e6  # ends of the finite-life line (cycles)

EXAMPLE_AMPLITUDE = 250.0 * MPA  # fully reversed amplitude marked on the S-N curve (Pa)
OPERATING_MEAN = 150.0 * MPA  # sigma_m of the operating point (Pa)
OPERATING_AMPLITUDE = 100.0 * MPA  # sigma_a of the operating point (Pa)

HISTORY_REVERSALS = 400  # turning points in the random block
HISTORY_MEAN = 60.0 * MPA  # mean of the random stress history (Pa)
HISTORY_SCALE = 115.0 * MPA  # standard deviation of the peaks about the mean (Pa)
SEED = 7

# Crack growth in ferrite-pearlite steel (Barsom and Rolfe), da/dN in m/cycle, K in MPa sqrt(m)
PARIS_C, PARIS_M = 6.9e-12, 3.0
PARIS_KIC = 60.0  # fracture toughness, illustrative (MPa sqrt(m))
CRACK_Y = 1.12  # geometry factor of a small edge crack

# Illustrative strain-life constants of a steel
SIGMA_F, B_FATIGUE = 1000.0, -0.09  # (MPa), (-)
EPS_F, C_FATIGUE = 0.6, -0.6
E_STEEL = 200e3  # (MPa)


def marin_factors(s_ut=S_UT, d=DIAMETER):
    """Surface (machined), size (rotating bending), load, temperature, reliability."""
    mm = d * 1e3
    if not 2.79 <= mm <= 254:
        raise ValueError("the size factor is defined for diameters of 2.79 to 254 mm")
    k_a = SURFACE_A * (s_ut / MPA) ** SURFACE_B
    k_b = 1.24 * mm**-0.107 if mm <= 51 else 1.51 * mm**-0.157
    return {"k_a": k_a, "k_b": k_b, "k_c": 1.0, "k_d": 1.0, "k_e": K_RELIABILITY}


def endurance_limits(s_ut=S_UT, d=DIAMETER):
    """Specimen endurance limit S'_e = 0.5 S_ut and the component value S_e (Pa)."""
    s_e_prime = 0.5 * s_ut if s_ut <= 1400 * MPA else 700 * MPA
    return s_e_prime, s_e_prime * np.prod(list(marin_factors(s_ut, d).values()))


def fatigue_strength_fraction(s_ut=S_UT):
    """Fraction f of S_ut reached at 10^3 cycles (sigma'_F = S_ut + 345 MPa estimate)."""
    s_e_prime, _ = endurance_limits(s_ut)
    sigma_f = s_ut + 345 * MPA
    b = -np.log10(sigma_f / s_e_prime) / np.log10(2 * N_KNEE)
    return sigma_f / s_ut * (2 * N_LOW) ** b


def basquin_constants(s_e, s_ut=S_UT):
    """Constants of S_f = a N^b through (10^3, f S_ut) and (10^6, S_e)."""
    f = fatigue_strength_fraction(s_ut)
    a = (f * s_ut) ** 2 / s_e
    b = -np.log10(f * s_ut / s_e) / 3.0
    return a, b


def fatigue_strength(n_cycles, s_e, s_ut=S_UT):
    """S-N curve: Basquin line up to the knee, endurance limit beyond (Pa)."""
    a, b = basquin_constants(s_e, s_ut)
    n = np.asarray(n_cycles, dtype=float)
    return np.where(n < N_KNEE, a * n**b, s_e)


def cycles_to_failure(amplitude, s_e, s_ut=S_UT):
    """Inverse of the S-N curve; infinite life at or below the endurance limit."""
    a, b = basquin_constants(s_e, s_ut)
    amp = np.asarray(amplitude, dtype=float)
    with np.errstate(divide="ignore"):
        life = (amp / a) ** (1.0 / b)
    return np.where(amp > s_e, life, np.inf)


def safety_goodman(sa, sm, s_e, s_ut=S_UT):
    return 1.0 / (sa / s_e + sm / s_ut)


def safety_soderberg(sa, sm, s_e, s_y=S_Y):
    return 1.0 / (sa / s_e + sm / s_y)


def safety_gerber(sa, sm, s_e, s_ut=S_UT):
    """Safety factor on a radial load line against the Gerber parabola."""
    if sm == 0:
        return s_e / sa
    ratio = 2 * sm * s_e / (s_ut * sa)
    return 0.5 * (s_ut / sm) ** 2 * (sa / s_e) * (-1 + np.sqrt(1 + ratio**2))


def safety_yield(sa, sm, s_y=S_Y):
    """Langer first-cycle yield line sigma_a + sigma_m = S_y."""
    return s_y / (sa + abs(sm))


def goodman_equivalent_amplitude(sa, sm, s_ut=S_UT):
    """Fully reversed amplitude with the same Goodman damage (tensile mean only).

    Infinite if the mean stress alone reaches the ultimate strength.
    """
    left = 1.0 - np.maximum(np.asarray(sm, dtype=float), 0.0) / s_ut
    with np.errstate(divide="ignore"):
        return np.where(left > 0, np.asarray(sa) / left, np.inf)


def turning_points(series):
    """Keep only the peaks and valleys (reversals) of a series."""
    x = np.asarray(series, dtype=float)
    x = x[np.concatenate(([True], np.diff(x) != 0))]
    if x.size < 3:
        return x
    slope = np.diff(x)
    keep = np.concatenate(([True], slope[1:] * slope[:-1] < 0, [True]))
    return x[keep]


def rainflow(series, repeating=False):
    """Rainflow counting (ASTM E1049-85, three-point method).

    Returns a list of (range, mean, count) with count 1.0 or 0.5. With
    repeating=True the series is one block of a history that repeats, so it is
    rotated to start and end at its largest peak; every cycle then closes and
    the largest range is counted once per block.
    """
    points = turning_points(series)
    if repeating:
        start = int(np.argmax(points))
        points = turning_points(np.concatenate((points[start:], points[: start + 1])))
    cycles = []
    stack = []
    for point in points:
        stack.append(point)
        while len(stack) >= 3:
            x_range = abs(stack[-1] - stack[-2])
            y_range = abs(stack[-2] - stack[-3])
            if x_range < y_range:
                break
            mean = 0.5 * (stack[-2] + stack[-3])
            if len(stack) == 3:
                cycles.append((y_range, mean, 0.5))
                stack.pop(0)
            else:
                cycles.append((y_range, mean, 1.0))
                last = stack.pop()
                del stack[-2:]
                stack.append(last)
    for a, b in zip(stack[:-1], stack[1:], strict=True):
        cycles.append((abs(b - a), 0.5 * (a + b), 0.5))
    return cycles


def miner_damage(cycles, s_e, s_ut=S_UT):
    """Palmgren-Miner damage sum of rainflow cycles and the per-cycle damage."""
    ranges, means, counts = (np.array(c) for c in zip(*cycles, strict=True))
    amp = goodman_equivalent_amplitude(ranges / 2, means, s_ut)
    damage = counts / cycles_to_failure(amp, s_e, s_ut)
    return damage.sum(), amp, counts, damage


def random_history(n=HISTORY_REVERSALS, seed=SEED):
    """Alternating peaks and valleys of a seeded random stress block (Pa)."""
    rng = np.random.default_rng(seed)
    size = np.abs(rng.normal(0.0, HISTORY_SCALE, n))
    sign = np.where(np.arange(n) % 2 == 0, 1.0, -1.0)
    return HISTORY_MEAN + sign * size


def crack_growth(a_i, stress_range, steps=400):
    """Return (cycles, depth in m) of an edge crack from a_i to fracture (R = 0).

    Integrates da/dN = C (Y range sqrt(pi a))^m exactly; stress in MPa. The depth at
    fracture follows from K_Ic = Y range sqrt(pi a), with sigma_max = range.
    """
    a_f = (PARIS_KIC / (CRACK_Y * stress_range)) ** 2 / np.pi
    if a_i >= a_f:
        raise ValueError("the crack is already longer than the critical depth")
    depth = np.geomspace(a_i, a_f, steps)
    p = 1.0 - PARIS_M / 2.0
    rate = PARIS_C * (CRACK_Y * stress_range * np.sqrt(np.pi)) ** PARIS_M
    return (depth**p - a_i**p) / (rate * p), depth


def strain_amplitude(reversals, mean_stress=0.0):
    """Strain-life curve with Morrow's mean-stress term; reversals = 2 N."""
    elastic = (SIGMA_F - mean_stress) / E_STEEL * reversals**B_FATIGUE
    return elastic + EPS_F * reversals**C_FATIGUE


def strain_life(amplitude, mean_stress=0.0):
    """Cycles to failure at a strain amplitude, by bisection in log(2N)."""

    def gap(log_reversals):
        return strain_amplitude(10.0**log_reversals, mean_stress) - amplitude

    return 0.5 * 10.0 ** brentq(gap, 0.0, 14.0)


def plot_sn(ax, s_e_prime, s_e):
    n = np.logspace(3, 8, 400)
    ax.loglog(n, fatigue_strength(n, s_e_prime) / MPA, label="polished specimen")
    ax.loglog(n, fatigue_strength(n, s_e) / MPA, label="machined shaft")
    for limit, color in ((s_e_prime, C.blue), (s_e, C.orange)):
        ax.text(
            1e8, 1.04 * limit / MPA, f"{limit / MPA:.0f} MPa", ha="right", color=color
        )
    amp = EXAMPLE_AMPLITUDE
    life = cycles_to_failure(amp, s_e)
    ax.plot([1e3, life, life], [amp / MPA, amp / MPA, 100], ":", color=C.gray, lw=1.5)
    ax.plot(life, amp / MPA, "o", color=C.orange, ms=8)
    ax.text(1.2 * life, 110, f"{round(float(life), -4):.0f} cycles", color=C.gray)
    ax.set(
        xlim=(1e3, 1e8),
        ylim=(100, 700),
        xlabel="cycles to failure",
        ylabel="stress amplitude [MPa]",
        title="Fully reversed stress",
    )
    ticks = [100, 150, 200, 300, 400, 500, 600]
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.legend(loc="upper right")


def plot_haigh(ax, s_e):
    sm = np.linspace(0, S_UT, 300)
    lines = (
        ("Gerber", sm, s_e * (1 - (sm / S_UT) ** 2), C.aqua),
        ("Goodman", sm, s_e * (1 - sm / S_UT), C.blue),
        ("Soderberg", sm, s_e * (1 - sm / S_Y), C.violet),
        ("yield", sm, S_Y - sm, C.red),
    )
    for name, x, y, color in lines:
        keep = y >= 0
        style = "--" if name == "yield" else "-"
        ax.plot(x[keep] / MPA, y[keep] / MPA, style, color=color, label=name)
    sa, smo = OPERATING_AMPLITUDE, OPERATING_MEAN
    n = safety_goodman(sa, smo, s_e)
    ax.plot([0, n * smo / MPA], [0, n * sa / MPA], ":", color=C.ink, lw=1.5)
    ax.plot(smo / MPA, sa / MPA, "o", color=C.ink, ms=8)
    ax.plot(n * smo / MPA, n * sa / MPA, "o", mfc="white", mec=C.blue, mew=2, ms=8)
    ax.text(smo / MPA - 12, sa / MPA + 5, "working stress", ha="right")
    ax.set(
        xlim=(0, 610),
        ylim=(0, 270),
        xlabel="mean stress [MPa]",
        ylabel="stress amplitude [MPa]",
        title="A steady pull lowers what is allowed",
    )
    ax.legend(loc="upper right")


def plot_rainflow(history, amp, counts, damage, s_e):
    """Part of the random history, its counted cycles and the damage they do."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    shown = 60
    axes[0].plot(np.arange(shown), history[:shown] / MPA, lw=1.4)
    axes[0].axhline(HISTORY_MEAN / MPA, color=C.gray, lw=1, ls="--")
    axes[0].set(
        xlabel="reversal",
        ylabel="stress [MPa]",
        title=f"Synthetic history, {shown} of {history.size}",
    )
    bins = np.linspace(0, amp.max() / MPA * 1.0001, 15)
    share = 100 * damage / damage.sum()
    for ax, weights, color, label, title in (
        (axes[1], counts, C.blue, "cycles per block", "Most cycles are small"),
        (axes[2], share, C.orange, "share of the damage [%]", "The damage is not"),
    ):
        ax.hist(amp / MPA, bins, weights=weights, color=color, rwidth=0.88)
        ax.axvline(s_e / MPA, color=C.red, lw=1.5, ls="--")
        ax.set(xlabel="equivalent amplitude [MPa]", ylabel=label, title=title)
        ax.text(s_e / MPA + 5, 0.9 * ax.get_ylim()[1], "$S_e$", color=C.red)
    fig.tight_layout()
    return fig


def plot_crack(stress_range=200.0):
    """Growth of an edge crack to fracture for three initial depths."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    for a_i, color in ((0.5e-3, C.aqua), (1e-3, C.blue), (2e-3, C.orange)):
        cycles, depth = crack_growth(a_i, stress_range)
        label = f"{1e3 * a_i:g} mm at the start"
        left.plot(cycles / 1e3, 1e3 * depth, color=color, label=label)
        left.plot(cycles[-1] / 1e3, 1e3 * depth[-1], "x", color=C.red, ms=10, mew=3)
    left.set(
        xlabel="thousand cycles",
        ylabel="crack depth [mm]",
        ylim=(0, 27),
        title=f"Slow, slow, then fast: range {stress_range:.0f} MPa",
    )
    left.legend(loc="upper left", fontsize=10)
    cycles, depth = crack_growth(1e-3, stress_range)
    k_range = CRACK_Y * stress_range * np.sqrt(np.pi * depth)
    right.semilogy(100 * cycles / cycles[-1], 1e9 * PARIS_C * k_range**PARIS_M)
    right.set(
        xlabel="life used up [%], 1 mm at the start",
        ylabel="growth per cycle [nm]",
        title="From nanometres to micrometres",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    s_e_prime, s_e = endurance_limits()
    for name, value in marin_factors().items():
        print(f"{name} = {value:.3f}")
    a, b = basquin_constants(s_e)
    print(f"S'_e = {s_e_prime / MPA:.1f} MPa, S_e = {s_e / MPA:.1f} MPa")
    print(f"f = {fatigue_strength_fraction():.4f}, a = {a / MPA:.1f} MPa, b = {b:.5f}")
    sa, sm = OPERATING_AMPLITUDE, OPERATING_MEAN
    print(
        f"operating point: Goodman {safety_goodman(sa, sm, s_e):.3f}, "
        f"Gerber {safety_gerber(sa, sm, s_e):.3f}, Soderberg "
        f"{safety_soderberg(sa, sm, s_e):.3f}, yield {safety_yield(sa, sm):.3f}"
    )
    history = random_history()
    cycles = rainflow(history, repeating=True)
    total, amp, counts, damage = miner_damage(cycles, s_e)
    print(
        f"rainflow: {counts.sum():.1f} cycles per block, Miner damage {total:.3e}, "
        f"life {1 / total:.0f} blocks"
    )
    for a_i in (0.5e-3, 1e-3, 2e-3):
        growth, depth = crack_growth(a_i, 200.0)
        print(
            f"crack from {1e3 * a_i:g} mm: {growth[-1]:.3g} cycles to "
            f"{1e3 * depth[-1]:.1f} mm"
        )
    print(f"strain amplitude 0.5 %: {strain_life(0.005):.0f} cycles")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    plot_sn(axes[0], s_e_prime, s_e)
    plot_haigh(axes[1], s_e)
    fig.tight_layout()
    figures = {
        "fatigue_sn_and_goodman.png": fig,
        "fatigue_rainflow_damage.png": plot_rainflow(history, amp, counts, damage, s_e),
        "fatigue_crack_growth.png": plot_crack(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
