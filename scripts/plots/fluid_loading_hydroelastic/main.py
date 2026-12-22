"""Structures that vibrate together with water: hull, pipe, confined rod and tank.

Four calculations in which the water changes a vibration. A ship's hull is
treated as a free beam with added mass, and the frequency at which it meets
the waves is compared with its own. A pipe that carries a fast flow is reduced
to a few bending modes; its eigenvalues show buckling when both ends are held
and flutter when one end is free. The added mass of a rod in a narrow channel
and the first sloshing period of a tank come from closed formulas.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

G = 9.81  # m/s^2

# Container ship, uniform hull (illustrative values).
SHIP_LENGTH = 300.0  # m
SHIP_STIFFNESS = 8e13  # EI (N m^2)
SHIP_MASS = 333e3  # kg/m
SHIP_ADDED_MASS = 450e3  # kg/m
SHIP_DAMPING = 0.015  # damping ratio of the two-node mode (-)

# Rubber hose that hangs from a tap (illustrative values).
HOSE_LENGTH = 1.5  # m
HOSE_OUTER, HOSE_INNER = 0.030, 0.020  # diameters (m)
HOSE_MODULUS = 10e6  # Pa
HOSE_DENSITY = 1100.0  # kg/m^3
RHO_WATER = 1000.0  # kg/m^3
N_MODES = 8  # bending modes of the pipe model

TANK_LENGTH = 40.0  # m


def free_beam_frequency(line_mass, length=SHIP_LENGTH, stiffness=SHIP_STIFFNESS):
    """Two-node bending frequency (Hz) of a uniform beam with free ends."""
    return 4.7300**2 / (2.0 * np.pi * length**2) * np.sqrt(stiffness / line_mass)


def encounter_frequency(period, speed):
    """Frequency (Hz) at which a ship meets head waves of a given period (s) at speed (m/s)."""
    omega = 2.0 * np.pi / np.asarray(period, dtype=float)
    return (omega + omega**2 * speed / G) / (2.0 * np.pi)


def confined_added_mass(gap_ratio):
    """Added mass over displaced mass of a cylinder inside a tube, b/a = gap_ratio."""
    b2 = np.asarray(gap_ratio, dtype=float) ** 2
    return (b2 + 1.0) / (b2 - 1.0)


def sloshing_period(depth, length=TANK_LENGTH, n=1):
    """Period (s) of the n-th sloshing mode of a rectangular tank."""
    k = n * np.pi / length
    return 2.0 * np.pi / np.sqrt(G * k * np.tanh(k * np.asarray(depth, dtype=float)))


def pipe_matrices(support, n_modes=N_MODES):
    """Galerkin matrices (stiffness, slope, curvature, gravity) of a unit pipe.

    ``support`` is "held" (both ends on hinges) or "free" (clamped at x = 0).
    The entries are the integrals of phi_i phi_j'''', phi_i phi_j', phi_i phi_j''
    and (1 - x) phi_i' phi_j', the last for the tension in a hanging pipe.
    """
    xg, wg = np.polynomial.legendre.leggauss(200)
    x, w = 0.5 * (xg + 1.0), 0.5 * wg
    if support == "held":
        roots = np.pi * np.arange(1, n_modes + 1)
        kx = np.outer(roots, x)
        phi, d1 = np.sqrt(2) * np.sin(kx), np.sqrt(2) * np.cos(kx) * roots[:, None]
        d2 = -phi * roots[:, None] ** 2
    elif support == "free":
        guesses = np.pi * (np.arange(1, n_modes + 1) - 0.5)
        roots = np.array(
            [
                brentq(lambda s: np.cos(s) + 1 / np.cosh(s), g - 0.4, g + 0.4)
                for g in guesses
            ]
        )
        sigma = (np.sinh(roots) - np.sin(roots)) / (np.cosh(roots) + np.cos(roots))
        s, kx = sigma[:, None], np.outer(roots, x)
        ch, sh, co, si = np.cosh(kx), np.sinh(kx), np.cos(kx), np.sin(kx)
        phi = ch - co - s * (sh - si)
        d1 = roots[:, None] * (sh + si - s * (ch - co))
        d2 = roots[:, None] ** 2 * (ch + co - s * (sh + si))
    else:
        raise ValueError("support must be 'held' or 'free'")
    tension = (d1 * w * (1.0 - x)) @ d1.T
    return np.diag(roots**4), (phi * w) @ d1.T, (phi * w) @ d2.T, tension


def pipe_eigenvalues(speed, beta, support, gravity=0.0):
    """Eigenvalues s of y'''' + u^2 y'' + 2 sqrt(beta) u y_t' + y_tt = 0.

    ``speed`` is u = U L sqrt(m_f / EI) and ``beta`` the share of the fluid in
    the total mass. Times are in units of L^2 sqrt((m_f + m_p) / EI). A pipe
    hanging from x = 0 is also stretched by its weight; ``gravity`` is
    (m_f + m_p) g L^3 / EI.
    """
    stiffness, slope, curvature, tension = pipe_matrices(support)
    stiffness = stiffness + gravity * tension
    n = len(stiffness)
    damping = 2.0 * np.sqrt(beta) * speed * slope
    lower = np.hstack((-(stiffness + speed**2 * curvature), -damping))
    return np.linalg.eigvals(
        np.vstack((np.hstack((np.zeros((n, n)), np.eye(n))), lower))
    )


def flutter_speed(beta, gravity=0.0):
    """Smallest dimensionless speed at which a pipe with a free end starts to grow."""
    speeds = np.linspace(0.5, 20.0, 400)
    growth = [pipe_eigenvalues(u, beta, "free", gravity).real.max() for u in speeds]
    first = int(np.argmax(np.array(growth) > 1e-6))
    return brentq(
        lambda u: pipe_eigenvalues(u, beta, "free", gravity).real.max(),
        speeds[first - 1],
        speeds[first],
    )


def hose_properties():
    """Bending stiffness, masses, mass share, weight number and speed scale of the hose."""
    stiffness = HOSE_MODULUS * np.pi * (HOSE_OUTER**4 - HOSE_INNER**4) / 64.0
    water = RHO_WATER * np.pi * HOSE_INNER**2 / 4.0
    wall = HOSE_DENSITY * np.pi * (HOSE_OUTER**2 - HOSE_INNER**2) / 4.0
    return {
        "stiffness": stiffness,
        "water": water,
        "wall": wall,
        "beta": water / (water + wall),
        "gravity": (water + wall) * G * HOSE_LENGTH**3 / stiffness,
        "scale": np.sqrt(stiffness / water) / HOSE_LENGTH,
    }


def make_hull_figure():
    """Encounter frequency against wave period, and a slam followed by whipping."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    dry = free_beam_frequency(SHIP_MASS)
    wet = free_beam_frequency(SHIP_MASS + SHIP_ADDED_MASS)
    ax = axes[0]
    period = np.linspace(3, 16, 300)
    for speed, color in ((0, C.gray), (6, C.aqua), (12, C.blue)):
        label = f"{speed} m/s" if speed else "at rest"
        ax.plot(period, encounter_frequency(period, speed), color=color, label=label)
    ax.axhline(dry, color=C.orange, ls="--", lw=1.4)
    ax.axhline(wet, color=C.orange)
    ax.text(15.9, dry + 0.015, "hull in air", color="#b54510", ha="right")
    ax.text(15.9, wet + 0.015, "hull in water", color="#b54510", ha="right")
    ax.set(xlim=(3, 16), ylim=(0, 1.05), xlabel="wave period [s]")
    ax.set(ylabel="frequency [Hz]", title="Sailing into waves reaches the hull's tone")
    ax.legend(loc="upper right", title="ship's speed", ncol=3)

    ax = axes[1]
    t = np.linspace(0, 40, 4000)
    wave = np.sin(2 * np.pi * t / 11.0)
    slam = 9.5
    omega = 2 * np.pi * wet
    ring = (
        0.45 * np.exp(-SHIP_DAMPING * omega * (t - slam)) * np.sin(omega * (t - slam))
    )
    ax.plot(t, wave + np.where(t > slam, ring, 0), color=C.blue, label="with whipping")
    ax.plot(t, wave, color=C.orange, lw=1.5, ls="--", label="wave alone")
    ax.axvline(slam, color=C.red, lw=1.3)
    ax.text(slam - 0.4, -1.5, "slam", color=C.red, ha="right")
    ax.set(xlim=(0, 40), ylim=(-1.7, 2.1), xlabel="time [s]")
    ax.set(
        ylabel="hull bending moment / wave part", title="A slam rings on (illustrative)"
    )
    ax.legend(loc="upper right", ncol=2)
    fig.tight_layout()
    return fig


def make_pipe_figure():
    """Frequencies of a pipe held at both ends, and growth rates of a hanging hose."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    ax = axes[0]
    speeds = np.linspace(0, np.pi, 160)
    first, second = [], []
    for u in speeds:
        tones = np.sort(np.abs(pipe_eigenvalues(u, 0.3, "held").imag))[::2]
        first.append(tones[0])
        second.append(tones[1])
    ax.plot(
        speeds / np.pi, np.array(first) / np.pi**2, color=C.blue, label="first mode"
    )
    ax.plot(
        speeds / np.pi, np.array(second) / np.pi**2, color=C.aqua, label="second mode"
    )
    ax.plot(1, 0, "o", color=C.red, ms=9, clip_on=False, zorder=5)
    ax.text(0.97, 0.15, "buckles", color=C.red, ha="right")
    ax.set(xlim=(0, 1.05), ylim=(0, 4.4), xlabel="flow speed / critical speed")
    ax.set(ylabel="frequency / first frequency at rest")
    ax.set_title("Both ends held: the pipe goes soft")
    ax.legend(loc="center left")

    ax = axes[1]
    hose = hose_properties()
    critical = flutter_speed(hose["beta"], hose["gravity"]) * hose["scale"]
    time_scale = HOSE_LENGTH**2 * np.sqrt(
        (hose["water"] + hose["wall"]) / hose["stiffness"]
    )
    speeds = np.linspace(0.02, 1.35 * critical, 220)
    growth = [
        pipe_eigenvalues(
            u / hose["scale"], hose["beta"], "free", hose["gravity"]
        ).real.max()
        / time_scale
        for u in speeds
    ]
    growth = np.array(growth)
    ax.axhline(0, color=C.gray, lw=1.2)
    ax.plot(speeds, np.where(growth <= 0, growth, np.nan), color=C.blue)
    ax.plot(speeds, np.where(growth > 0, growth, np.nan), color=C.red)
    ax.plot(critical, 0, "o", color=C.ink, zorder=5)
    ax.text(critical - 0.15, 0.12, f"{critical:.1f} m/s", ha="right")
    ax.text(0.5, 0.35, "motion grows", color=C.red)
    ax.text(0.3, -3.3, "motion dies out", color=C.blue)
    ax.set(xlim=(0, speeds[-1]), xlabel="flow speed [m/s]")
    ax.set(ylabel="growth rate [1/s]", title="One end free: the hose starts to thrash")
    fig.tight_layout()
    return fig


def make_confinement_figure():
    """Added mass in a narrow gap, and sloshing period against filling."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
    ax = axes[0]
    ratio = np.linspace(1.05, 4, 300)
    ax.plot(ratio, confined_added_mass(ratio), color=C.blue)
    ax.axhline(1, color=C.gray, ls="--", lw=1.3)
    ax.text(3.95, 0.35, "open water", color=C.gray, ha="right")
    ax.plot(1.4, confined_added_mass(1.4), "o", color=C.ink)
    ax.text(
        1.47, confined_added_mass(1.4) + 0.1, f"{confined_added_mass(1.4):.1f} at 1.4"
    )
    ax.set(xlim=(1, 4), ylim=(0, 12), xlabel="tube radius / rod radius")
    ax.set(ylabel="added mass / displaced mass", title="Water in a gap is heavy")

    ax = axes[1]
    fill = np.linspace(1, 27, 300)
    for length, color in ((40.0, C.blue), (20.0, C.aqua)):
        ax.plot(
            fill, sloshing_period(fill, length), color=color, label=f"{length:g} m long"
        )
    ax.axhspan(7, 10, color=C.orange, alpha=0.18, lw=0)
    ax.text(26.5, 9.3, "pitching of the ship", color="#b54510", ha="right")
    ax.set(xlim=(0, 27), ylim=(0, 20), xlabel="depth of the liquid [m]")
    ax.set(ylabel="first sloshing period [s]", title="A long tank answers the ship")
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    dry = free_beam_frequency(SHIP_MASS)
    wet = free_beam_frequency(SHIP_MASS + SHIP_ADDED_MASS)
    period = brentq(lambda t: encounter_frequency(t, 12.0) - wet, 3.0, 16.0)
    print(
        f"hull: {dry:.3f} Hz in air, {wet:.3f} Hz in water; at 12 m/s met by waves "
        f"of {period:.2f} s, {G * period**2 / (2 * np.pi):.0f} m long"
    )
    hose = hose_properties()
    u = flutter_speed(hose["beta"], hose["gravity"])
    weightless = flutter_speed(hose["beta"])
    print(
        f"hose: EI = {hose['stiffness']:.3f} N m^2, water {hose['water']:.3f} kg/m, "
        f"wall {hose['wall']:.3f} kg/m, beta = {hose['beta']:.3f}, "
        f"weight number {hose['gravity']:.0f}, flutter at u = {u:.2f}, that is "
        f"{u * hose['scale']:.2f} m/s (without gravity {weightless * hose['scale']:.2f} m/s)"
    )
    print(f"flutter speed for beta near 0: u = {flutter_speed(1e-3):.2f}")
    print(f"rod in a tube, b/a = 1.4: added mass {confined_added_mass(1.4):.2f}")
    for depth in (10.0, 20.0):
        print(
            f"tank of 40 m filled to {depth:g} m: period {sloshing_period(depth):.2f} s"
        )

    use_note_style()
    finish_figures(
        {
            "hull_girder.png": make_hull_figure(),
            "pipe_conveying_fluid.png": make_pipe_figure(),
            "gap_and_tank.png": make_confinement_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
