"""Compare the ideal gas law with the van der Waals and Peng-Robinson equations.

Draws carbon dioxide isotherms with the liquid-vapour plateau found by Maxwell's
equal-area rule, the compressibility factor of three gases, and the pressure and
density of a dry atmosphere with a constant lapse rate.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.optimize import brentq

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

R_U = 8.314462618  # universal gas constant [J/(mol K)]
# critical temperature [K], critical pressure [Pa], acentric factor
GASES = {
    "nitrogen": (126.19, 3.3958e6, 0.0372),
    "methane": (190.56, 4.5992e6, 0.0114),
    "carbon dioxide": (304.13, 7.3773e6, 0.2239),
}
T0, P0, LAPSE, G, R_AIR = 288.15, 101325.0, 0.0065, 9.81, 287.0  # sea level, SI units


def vdw_constants(gas="carbon dioxide"):
    """a [Pa m^6/mol^2] and b [m^3/mol] fixed by the critical point."""
    tc, pc, _ = GASES[gas]
    return 27 * (R_U * tc) ** 2 / (64 * pc), R_U * tc / (8 * pc)


def vdw_pressure(v, t, a, b):
    return R_U * t / (v - b) - a / v**2


def vdw_volumes(p, t, a, b):
    """Real molar volumes above b at pressure p, in increasing order."""
    roots = np.roots([p, -(p * b + R_U * t), a, -a * b])
    real = np.sort(roots[np.abs(roots.imag) < 1e-7 * np.abs(roots)].real)
    return real[real > b]


def vdw_saturation(t, a, b):
    """Pressure at which Maxwell's two areas are equal, with both volumes."""

    def spinodal(v):  # slope dp/dv, zero at both ends of the unstable branch
        return -R_U * t / (v - b) ** 2 + 2 * a / v**3

    low_v = brentq(spinodal, 1.0001 * b, 3 * b)
    high_v = brentq(spinodal, 3 * b, 1000 * b)

    def area(p):
        v = vdw_volumes(p, t, a, b)
        integral = R_U * t * np.log((v[-1] - b) / (v[0] - b)) + a / v[-1] - a / v[0]
        return integral - p * (v[-1] - v[0])

    top = vdw_pressure(high_v, t, a, b)
    bottom = max(vdw_pressure(low_v, t, a, b), 1e-6 * top)
    margin = 1e-9 * top
    p = brentq(area, bottom + margin, top - margin)
    v = vdw_volumes(p, t, a, b)
    return p, v[0], v[-1]


def peng_robinson_z(p, t, gas):
    """Compressibility factor of the gas phase from the Peng-Robinson equation."""
    tc, pc, omega = GASES[gas]
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    alpha = (1 + kappa * (1 - np.sqrt(t / tc))) ** 2
    big_a = 0.45724 * alpha * (p / pc) / (t / tc) ** 2
    big_b = 0.07780 * (p / pc) / (t / tc)
    roots = np.roots(
        [
            1,
            big_b - 1,
            big_a - 2 * big_b - 3 * big_b**2,
            big_b**3 + big_b**2 - big_a * big_b,
        ]
    )
    return roots[np.abs(roots.imag) < 1e-7].real.max()


def atmosphere(z):
    """Temperature, pressure and density at height z [m] in the troposphere."""
    t = T0 - LAPSE * np.asarray(z)
    p = P0 * (t / T0) ** (G / (R_AIR * LAPSE))
    return t, p, p / (R_AIR * t)


def plot_isotherms():
    a, b = vdw_constants()
    fig, ax = plt.subplots(figsize=(8.4, 5))
    v = np.logspace(np.log10(5.2e-5), -3, 500)
    for t, color in ((340, C.aqua), (304.13, C.blue), (280, C.orange)):
        p = vdw_pressure(v, t, a, b)
        if t < 300:
            level, liquid, vapour = vdw_saturation(t, a, b)
            middle = (v > liquid) & (v < vapour)
            ax.plot(1e6 * v[middle], p[middle] / 1e6, ":", color=color, lw=1.3)
            p = np.where(middle, level, p)
        ax.plot(1e6 * v, p / 1e6, color=color, label=f"{t:.0f} K")
    ax.plot(
        1e6 * v, R_U * 340 / v / 1e6, "--", color=C.gray, lw=1.3, label="ideal, 340 K"
    )
    dome = np.linspace(230, 304, 80)
    data = np.array([vdw_saturation(t, a, b) for t in dome])
    ax.fill(
        1e6 * np.concatenate([data[:, 1], data[::-1, 2]]),
        np.concatenate([data[:, 0], data[::-1, 0]]) / 1e6,
        color=C.light, alpha=0.45, lw=0,
    )  # fmt: skip
    ax.text(155, 4.15, "liquid and vapour", color=C.gray)
    ax.set_xscale("log")
    ax.set(
        xlabel="molar volume [cm$^3$/mol]",
        ylabel="pressure [MPa]",
        xlim=(60, 1000),
        ylim=(2.5, 16),
        title="Van der Waals isotherms of carbon dioxide",
    )
    ax.set_xticks([100, 200, 500, 1000], ["100", "200", "500", "1000"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="upper right")
    return fig


def plot_compressibility():
    fig, ax = plt.subplots(figsize=(8, 4.7))
    p = np.linspace(1e4, 40e6, 400)
    for gas, color in zip(GASES, (C.blue, C.aqua, C.orange)):
        z = np.array([peng_robinson_z(q, 320, gas) for q in p])
        ax.plot(p / 1e6, z, color=color, label=gas)
    ax.axhline(1, color=C.gray, lw=1, ls="--")
    ax.text(39.5, 1.03, "ideal gas", color=C.gray, ha="right")
    ax.set(
        xlabel="pressure [MPa]",
        ylabel=r"$Z = p/(\rho R T)$",
        ylim=(0, 1.3),
        title="At 320 K nitrogen is nearly ideal, carbon dioxide is not",
    )
    ax.legend(loc="lower right")
    return fig


def plot_atmosphere():
    fig, ax = plt.subplots(figsize=(8, 4.6))
    z = np.linspace(0, 11000, 200)
    t, p, rho = atmosphere(z)
    ratios = ((t / T0, "temperature"), (rho / rho[0], "density"), (p / P0, "pressure"))
    for (ratio, label), color in zip(ratios, (C.orange, C.aqua, C.blue)):
        ax.plot(ratio, z / 1000, color=color, label=label)
    ax.legend(loc="lower left")
    ax.set(
        xlabel="fraction of the sea-level value",
        ylabel="height [km]",
        xlim=(0, 1.02),
        ylim=(0, 11),
        title="Two thirds of the density is gone at airliner height",
    )
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    a, b = vdw_constants()
    print(f"CO2: a = {a:.4f} Pa m^6/mol^2, b = {b:.3e} m^3/mol")
    print(
        f"saturation at 280 K: {vdw_saturation(280, a, b)[0] / 1e6:.2f} MPa (van der Waals)"
    )
    figures = {
        "state_isotherms.png": plot_isotherms(),
        "state_compressibility.png": plot_compressibility(),
        "state_atmosphere.png": plot_atmosphere(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
