"""Quasi-one-dimensional flow through a converging-diverging nozzle.

The nozzle has a parabolic upper wall and an exit twice as large as its throat.
The Mach number follows from the area-Mach relation, and a normal shock is placed
in the diverging part when the back pressure calls for one. The figures show the
design flow, the reason a supersonic stream needs a growing area, the pressure
along the nozzle for several back pressures, and the choking of the mass flow.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats (air) [-]
X_THROAT, X_EXIT = 1.0, 2.0  # inlet at x = 0 [throat distances]
H_THROAT = 0.4  # throat height; unit depth, so height = area [same units]
AREA_RATIO = 2.0  # exit (and inlet) area over throat area [-]


def nozzle_height(x):
    """Height of the upper wall: a parabola with its minimum at the throat."""
    x = np.asarray(x, dtype=float)
    return H_THROAT * (1 + (AREA_RATIO - 1) * (x - X_THROAT) ** 2)


def nozzle_slope(x):
    """Derivative dh/dx of the upper wall."""
    return 2 * H_THROAT * (AREA_RATIO - 1) * (np.asarray(x, dtype=float) - X_THROAT)


def temperature_ratio(mach, gamma=GAMMA):
    """T/T0 in adiabatic flow."""
    return 1 / (1 + 0.5 * (gamma - 1) * np.asarray(mach, dtype=float) ** 2)


def pressure_ratio(mach, gamma=GAMMA):
    """Isentropic p/p0."""
    return temperature_ratio(mach, gamma) ** (gamma / (gamma - 1))


def mach_from_pressure(ratio, gamma=GAMMA):
    """Mach number at which the isentropic p/p0 equals ratio."""
    return np.sqrt(2 / (gamma - 1) * (ratio ** ((1 - gamma) / gamma) - 1))


def area_ratio(mach, gamma=GAMMA):
    """Isentropic area ratio A/A* as a function of Mach number."""
    term = 2.0 / (gamma + 1.0) * (1.0 + 0.5 * (gamma - 1.0) * mach**2)
    return term ** ((gamma + 1.0) / (2.0 * (gamma - 1.0))) / mach


def mach_from_area_ratio(ratio, supersonic, gamma=GAMMA, iterations=60):
    """Invert A/A* = f(M) by bisection on the subsonic or supersonic branch.

    ``ratio`` and ``supersonic`` are broadcast element-wise. f(M) decreases on
    0 < M < 1 and increases on M > 1, so each branch has one root for ratio >= 1.
    """
    ratio, supersonic = np.broadcast_arrays(np.asarray(ratio, dtype=float), supersonic)
    if np.any(ratio < 1 - 1e-9):
        raise ValueError("A/A* cannot be smaller than one")
    lo = np.where(supersonic, 1.0, 0.0)
    hi = np.where(supersonic, 2.0, 1.0)
    while np.any(short := supersonic & (area_ratio(hi, gamma) < ratio)):
        hi = np.where(short, 2 * hi, hi)
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        # Subsonic: f too big means M too small. Supersonic: f too big, M too big.
        move_lo = (area_ratio(mid, gamma) > ratio) != supersonic
        lo, hi = np.where(move_lo, mid, lo), np.where(move_lo, hi, mid)
    return 0.5 * (lo + hi)


def shock_mach(mach, gamma=GAMMA):
    """Mach number behind a normal shock."""
    top = 1 + 0.5 * (gamma - 1) * mach**2
    return np.sqrt(top / (gamma * mach**2 - 0.5 * (gamma - 1)))


def shock_pressure(mach, gamma=GAMMA):
    """Static pressure ratio p2/p1 across a normal shock."""
    return 1 + 2 * gamma / (gamma + 1) * (mach**2 - 1)


def shock_total_pressure(mach, gamma=GAMMA):
    """Total pressure ratio p02/p01 across a normal shock."""
    behind = shock_mach(mach, gamma)
    ratio = pressure_ratio(mach, gamma) / pressure_ratio(behind, gamma)
    return shock_pressure(mach, gamma) * ratio


def critical_pressures(exit_ratio=AREA_RATIO, gamma=GAMMA):
    """p_b/p0 for a just-sonic throat, a shock in the exit plane, and the design."""
    slow, fast = mach_from_area_ratio(exit_ratio, [False, True], gamma)
    design = pressure_ratio(fast, gamma)
    return pressure_ratio(slow, gamma), design * shock_pressure(fast, gamma), design


def shock_position(back, exit_ratio=AREA_RATIO, gamma=GAMMA):
    """Return (M1, A/A_throat) of the normal shock for a back pressure p_b/p0.

    Mass conservation gives p_e A_e / (p02 A2*) = (p_b/p0) (A_e/A_t), which fixes
    the exit Mach number, then p02, then the shock strength.
    """
    first, second, _ = critical_pressures(exit_ratio, gamma)
    if not second <= back <= first:
        raise ValueError("no normal shock stands inside the nozzle at this pressure")
    lo, hi = 1.0, float(mach_from_area_ratio(exit_ratio, True, gamma))
    for _ in range(60):  # a stronger shock lowers the exit pressure
        mid = 0.5 * (lo + hi)
        total = shock_total_pressure(mid, gamma)
        exit_mach = mach_from_area_ratio(max(exit_ratio * total, 1.0), False, gamma)
        too_weak = total * pressure_ratio(exit_mach, gamma) > back
        lo, hi = (mid, hi) if too_weak else (lo, mid)
    mach = 0.5 * (lo + hi)
    return mach, float(area_ratio(mach, gamma))


def nozzle_state(x, back, gamma=GAMMA):
    """Mach number and p/p0 (upstream total pressure) along the nozzle."""
    x = np.asarray(x, dtype=float)
    area = nozzle_height(x) / H_THROAT
    first, second, _ = critical_pressures(AREA_RATIO, gamma)
    if not 0 < back < 1:
        raise ValueError("the back pressure must lie between 0 and p0")
    if back > first:  # the throat is not sonic: A* follows from the exit state
        sonic = AREA_RATIO / area_ratio(mach_from_pressure(back, gamma), gamma)
        mach = mach_from_area_ratio(area / sonic, False, gamma)
        return mach, pressure_ratio(mach, gamma)
    mach = mach_from_area_ratio(area, x > X_THROAT, gamma)
    total = np.ones_like(mach)
    if back > second:
        strength, shock_area = shock_position(back, AREA_RATIO, gamma)
        loss = shock_total_pressure(strength, gamma)
        behind = (x > X_THROAT) & (area > shock_area)
        # The sonic area grows as the total pressure falls: A2* = A* p01/p02.
        slow = mach_from_area_ratio(np.maximum(area * loss, 1.0), False, gamma)
        mach, total = np.where(behind, slow, mach), np.where(behind, loss, total)
    return mach, total * pressure_ratio(mach, gamma)


def mass_flow(back, exit_ratio=1.0, gamma=GAMMA):
    """Mass flow over its choked value; exit_ratio = 1 is a converging nozzle."""
    if exit_ratio > 1:
        limit = critical_pressures(exit_ratio, gamma)[0]
    else:
        limit = pressure_ratio(1.0, gamma)
    exit_mach = mach_from_pressure(np.maximum(back, limit), gamma)
    # The floor avoids 0/0 at p_b = p0, where the gas is at rest.
    return exit_ratio / area_ratio(np.maximum(exit_mach, 1e-12), gamma)


def plot_design_flow():
    """Mach number and streamlines at the design condition."""
    x, share = np.linspace(0, X_EXIT, 401), np.linspace(0, 1, 60)
    X, S = np.meshgrid(x, share)
    mach = np.broadcast_to(
        mach_from_area_ratio(nozzle_height(x) / H_THROAT, x > X_THROAT), X.shape
    )
    fig, ax = plt.subplots(figsize=(9, 3.9))
    levels = np.arange(0.2, 2.41, 0.2)
    filled = ax.contourf(X, S * nozzle_height(X), mach, levels, cmap=BLUES)
    fig.colorbar(filled, ax=ax, label="Mach number")
    for part in np.linspace(0, 1, 9)[1:-1]:  # equal mass flow between neighbours
        ax.plot(x, part * nozzle_height(x), color="white", lw=1)
    ax.plot(x, nozzle_height(x), color=C.ink, lw=2.5)
    ax.plot(x, 0 * x, color=C.ink, lw=2.5)
    ax.axvline(X_THROAT, ymax=0.47, color=C.orange, ls="--", lw=1.5)
    ax.text(X_THROAT, 0.45, "throat: M = 1", ha="center", color=C.orange)
    ax.text(0.03, 0.83, f"M = {mach[0, 0]:.2f}", color=C.ink)
    ax.text(X_EXIT - 0.03, 0.83, f"M = {mach[0, -1]:.2f}", ha="right", color=C.ink)
    ax.set(
        xlabel="distance from the inlet x / (inlet-to-throat length)",
        ylabel="height y",
        ylim=(0, 0.92),
        title="The stream keeps accelerating after the throat",
    )
    ax.grid(False)
    return fig


def plot_area_mach():
    """Why the area must grow: velocity, density and their product."""
    mach = np.linspace(0.02, 3, 400)
    temperature = temperature_ratio(mach)
    speed = mach * np.sqrt(temperature)  # V/a0
    density = temperature ** (1 / (GAMMA - 1))
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    left.plot(mach, speed, color=C.orange, label=r"speed $V/a_0$")
    left.plot(mach, density, color=C.aqua, label=r"density $\rho/\rho_0$")
    flux = 1 / area_ratio(mach)
    left.plot(mach, flux, color=C.blue, lw=3, label=r"mass flux $\rho V/\rho^*V^*$")
    left.set(xlabel="Mach number M", ylim=(0, 2.1), title="Mass flux peaks at M = 1")
    left.legend(loc="upper left", fontsize=11)
    right.plot(mach, area_ratio(mach), color=C.blue)
    right.axhline(2, color=C.gray, lw=1, ls="--")
    roots = mach_from_area_ratio(2.0, [False, True])
    right.plot(roots, [2, 2], "o", color=C.orange, ms=8)
    for root, shift in zip(roots, (0.1, -0.75), strict=True):
        right.text(root + shift, 2.12, f"M = {root:.3f}", color=C.ink)
    right.set(
        xlabel="Mach number M", ylabel=r"area ratio $A/A^*$", ylim=(0, 5),
        title="Every area above A* has two answers",
    )  # fmt: skip
    for ax in (left, right):
        ax.axvline(1, color=C.gray, lw=1, ls=":")
        ax.set_xlim(0, 3)
    fig.tight_layout()
    return fig


def plot_regimes():
    """Mach number and pressure along the nozzle for four back pressures."""
    x = np.linspace(0, X_EXIT, 2001)
    design = critical_pressures()[2]
    cases = [
        (0.97, C.gray, "0.97: subsonic, not choked"),
        (0.80, C.orange, "0.80: shock at M = 1.66"),
        (0.60, C.violet, "0.60: stronger shock, farther down"),
        (design, C.blue, f"{design:.3f}: design, no shock"),
    ]
    fig, (upper, lower) = plt.subplots(2, 1, figsize=(9, 7.4), sharex=True)
    for back, color, label in cases:
        mach, pressure = nozzle_state(x, back)
        # A case with a shock follows the design curve until the jump.
        start = np.argmax(np.abs(np.diff(mach)) > 0.1)
        upper.plot(x[start:], mach[start:], color=color, label=label)
        lower.plot(x[start:], pressure[start:], color=color)
        lower.plot(X_EXIT, back, "o", color=color, clip_on=False, zorder=4)
    upper.axhline(1, color=C.gray, lw=1, ls=":")
    upper.set(ylabel="Mach number M", title="The back pressure decides where M drops")
    upper.legend(title=r"back pressure $p_b/p_0$", loc="upper left", fontsize=11)
    lower.axhline(pressure_ratio(1), color=C.gray, lw=1, ls=":")
    lower.text(0.02, 0.545, r"$p^*/p_0 = 0.528$", color=C.gray)
    lower.text(1.03, 0.04, "throat", color=C.gray)
    lower.set(
        xlabel="distance from the inlet x / (inlet-to-throat length)",
        ylabel=r"pressure $p/p_0$",
        ylim=(0, 1.02),
        xlim=(0, X_EXIT),
        title="All choked cases share one curve up to the shock",
    )
    for ax in (upper, lower):
        ax.axvline(X_THROAT, color=C.gray, lw=1, ls=":")
    fig.tight_layout()
    return fig


def plot_mass_flow():
    """Mass flow against back pressure for both kinds of nozzle."""
    back = np.linspace(0, 1, 1001)
    fig, ax = plt.subplots(figsize=(8, 4.4))
    ax.plot(back, mass_flow(back), color=C.blue, label="converging nozzle")
    ax.plot(
        back, mass_flow(back, AREA_RATIO), color=C.orange,
        label=r"converging-diverging, $A_e/A_t = 2$",
    )  # fmt: skip
    for limit, color, side in (
        (pressure_ratio(1.0), C.blue, "right"),
        (critical_pressures()[0], C.orange, "left"),
    ):
        ax.plot(limit, 1, "o", color=color, ms=8)
        shift = -0.01 if side == "right" else 0.01
        ax.text(limit + shift, 1.03, f"{limit:.3f}", ha=side, color=C.ink)
    ax.set(
        xlabel=r"back pressure $p_b/p_0$",
        ylabel=r"mass flow $\dot m/\dot m_{max}$",
        ylim=(0, 1.15),
        xlim=(0, 1.04),
        title="Below a critical back pressure the mass flow stops rising",
    )
    ax.legend(loc="lower left")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    first, second, design = critical_pressures()
    slow, fast = mach_from_area_ratio(AREA_RATIO, [False, True])
    print(f"A_e/A_t = {AREA_RATIO}: exit M = {slow:.4f} (subsonic) or {fast:.4f}")
    print(f"critical p_b/p0 = {first:.4f}, {second:.4f}, {design:.4f}")
    mach, area = shock_position(0.8)
    print(f"p_b/p0 = 0.8: normal shock at M = {mach:.3f}, A/A_t = {area:.3f}")
    figures = {
        "nozzle_flow.png": plot_design_flow(),
        "nozzle_area_mach.png": plot_area_mach(),
        "nozzle_regimes.png": plot_regimes(),
        "nozzle_mass_flow.png": plot_mass_flow(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
