"""Chord Reynolds numbers of flyers from fruit flies to airliners.

Computes Re = V c / nu for a range of flight speeds V and a typical mean wing
chord c of each flyer (sea-level air, except the airliner at cruise), draws
the ranges on a logarithmic axis with the band in which laminar separation
and transition dominate airfoil behaviour shaded, and plots the flat-plate
skin-friction coefficient of laminar, turbulent and transitional boundary
layers over the same Reynolds-number range.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

RHO_SL = 1.225  # kg/m^3, sea-level density (ISA)
MU_SL = 1.789e-5  # Pa s, sea-level dynamic viscosity (ISA)
RHO_CRUISE = 0.364  # kg/m^3 at 11 km (ISA)
MU_CRUISE = 1.422e-5  # Pa s at 11 km (ISA, 216.65 K)
NU_SL = MU_SL / RHO_SL  # m^2/s
NU_CRUISE = MU_CRUISE / RHO_CRUISE  # m^2/s

# (name, mean chord in m, lowest and highest speed in m/s, kinematic viscosity).
# Insect speeds are wing speeds in flapping flight, not body speeds.
FLYERS = (
    ("Fruit fly", 0.0008, 1.5, 3.0, NU_SL),
    ("Honeybee", 0.003, 5.0, 7.0, NU_SL),
    ("Dragonfly", 0.008, 3.0, 8.0, NU_SL),
    ("Hummingbird", 0.012, 5.0, 10.0, NU_SL),
    ("Sparrow", 0.05, 8.0, 12.0, NU_SL),
    ("Pigeon", 0.10, 10.0, 20.0, NU_SL),
    ("Model glider", 0.20, 8.0, 15.0, NU_SL),
    ("Albatross", 0.20, 10.0, 25.0, NU_SL),
    ("Small UAV", 0.30, 15.0, 30.0, NU_SL),
    ("Sailplane", 0.65, 25.0, 60.0, NU_SL),
    ("Hang glider", 1.5, 8.0, 25.0, NU_SL),
    ("Light aircraft", 1.5, 26.0, 60.0, NU_SL),
    ("Airliner, take-off", 5.0, 75.0, 85.0, NU_SL),
    ("Airliner, cruise 11 km", 5.0, 220.0, 250.0, NU_CRUISE),
)
LOW_RE_BAND = (5e4, 1e6)  # separation bubbles and transition dominate
RE_CRIT_PLATE = 5e5  # flat-plate transition Reynolds number


def reynolds(speed, chord, nu=NU_SL):
    """Chord Reynolds number V c / nu."""
    return np.asarray(speed) * chord / nu


def flyer_ranges(flyers=FLYERS):
    """List of (name, Re_low, Re_high)."""
    return [
        (n, reynolds(v1, c, nu), reynolds(v2, c, nu)) for n, c, v1, v2, nu in flyers
    ]


def cf_laminar(re):
    """Blasius mean skin friction of a laminar flat plate."""
    return 1.328 / np.sqrt(re)


def cf_turbulent(re):
    """Prandtl one-seventh-power mean skin friction, turbulent from the edge."""
    return 0.074 / re**0.2


def cf_transitional(re, re_crit=RE_CRIT_PLATE):
    """Laminar up to re_crit, then turbulent (Prandtl-Schlichting correction)."""
    re = np.asarray(re, dtype=float)
    a = re_crit * (0.074 / re_crit**0.2 - 1.328 / np.sqrt(re_crit))
    return np.where(re < re_crit, cf_laminar(re), cf_turbulent(re) - a / re)


def plot_scale():
    """Reynolds numbers of flyers, and plate friction over the same range."""
    ranges = flyer_ranges()
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(12.5, 5.6), gridspec_kw=dict(width_ratios=[1.25, 1])
    )
    for i, (name, low, high) in enumerate(ranges):
        left.plot([low, high], [i, i], lw=7, color=C.blue, solid_capstyle="round")
        left.text(low / 1.6, i, name, va="center", ha="right", fontsize=10)
    left.text(1.3e6, 1.5, "a laminar layer\nmay separate", color=C.orange, va="center")
    left.set(xscale="log", xlim=(1.5, 1e8), ylim=(-0.8, len(ranges) - 0.2))
    left.set_yticks([])
    left.spines["left"].set_visible(False)
    left.set_xlabel(r"chord Reynolds number $Vc/\nu$")
    left.set_title("From fruit fly to airliner")

    re = np.logspace(3.5, 8, 400)
    right.loglog(re, cf_laminar(re), color=C.blue, label="laminar")
    right.loglog(re, cf_turbulent(re), color=C.orange, label="turbulent")
    mixed = r"transition at $Re_x = 5\times10^5$"
    right.loglog(re, cf_transitional(re), "--", color=C.ink, lw=1.5, label=mixed)
    right.set(xlim=(re[0], re[-1]), ylim=(1e-3, 3e-2))
    right.set(xlabel="plate Reynolds number", ylabel="mean friction coefficient")
    right.set_title("Friction of a flat plate, one side")
    right.legend(fontsize=10)
    for ax in (left, right):
        ax.axvspan(*LOW_RE_BAND, color=C.orange, alpha=0.12, lw=0)
    fig.tight_layout()
    return fig, ranges


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    fig, ranges = plot_scale()
    print(f"nu at sea level = {NU_SL:.3e} m^2/s, at 11 km = {NU_CRUISE:.3e} m^2/s")
    for name, lo, hi in ranges:
        print(f"  {name:24s} Re = {lo:9.3g} to {hi:9.3g}")
    finish_figures(
        {"airplane_reynolds_number_scale.png": fig},
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
