"""Shock waves and expansion fans in air, computed from the exact relations.

The figures show a pressure pulse steepening into a shock, the jumps and the
total-pressure loss across a normal shock, the theta-beta-M diagram of oblique
shocks, and Mach 2 flow into and around a corner.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, minimize_scalar

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

GAMMA = 1.4  # ratio of specific heats (air) [-]
SOUND_SPEED = 340.3  # still air at 288.15 K [m/s]
PULSE_PRESSURE = 0.2  # peak overpressure of the steepening pulse / p0 [-]
PULSE_LENGTH = 1.0  # length of the pulse [m]
MACH = 2.0  # stream in the wedge and corner figure [-]
TURN = np.radians(10.0)  # angle of the wedge and of the corner [rad]


def total_pressure(mach, gamma=GAMMA):
    """Isentropic p0/p."""
    return (1 + 0.5 * (gamma - 1) * np.asarray(mach) ** 2) ** (gamma / (gamma - 1))


def normal_shock(mach, gamma=GAMMA):
    """Jumps across a normal shock as a dictionary.

    Keys: mach (behind), p, rho, T, p0 (behind over ahead) and s, the entropy
    rise in units of R. M < 1 returns the unphysical algebraic solution.
    """
    m2 = np.asarray(mach, dtype=float) ** 2
    pressure = 1 + 2 * gamma / (gamma + 1) * (m2 - 1)
    density = (gamma + 1) * m2 / ((gamma - 1) * m2 + 2)
    behind = np.sqrt((1 + 0.5 * (gamma - 1) * m2) / (gamma * m2 - 0.5 * (gamma - 1)))
    total = pressure * total_pressure(behind, gamma) / total_pressure(mach, gamma)
    return {
        "mach": behind,
        "p": pressure,
        "rho": density,
        "T": pressure / density,
        "p0": total,
        "s": -np.log(total),
    }


def rayleigh_pitot(mach, gamma=GAMMA):
    """Pitot pressure over static pressure, p02/p1, in a supersonic stream."""
    return normal_shock(mach, gamma)["p0"] * total_pressure(mach, gamma)


def turning_angle(beta, mach, gamma=GAMMA):
    """Flow deflection theta [rad] behind an oblique shock at wave angle beta."""
    top = mach**2 * np.sin(beta) ** 2 - 1
    return np.arctan(
        2 / np.tan(beta) * top / (mach**2 * (gamma + np.cos(2 * beta)) + 2)
    )


def maximum_turning(mach, gamma=GAMMA):
    """Largest deflection of an attached shock and its wave angle [rad]."""
    result = minimize_scalar(
        lambda beta: -turning_angle(beta, mach, gamma),
        bounds=(np.arcsin(1 / mach), np.pi / 2),
        method="bounded",
        options={"xatol": 1e-12},
    )
    return -result.fun, result.x


def wave_angle(theta, mach, strong=False, gamma=GAMMA):
    """Wave angle beta [rad] of the weak or strong oblique shock."""
    limit, beta_limit = maximum_turning(mach, gamma)
    if theta > limit:
        raise ValueError("the shock detaches: theta exceeds its maximum")
    ends = (beta_limit, np.pi / 2) if strong else (np.arcsin(1 / mach), beta_limit)
    return brentq(lambda beta: turning_angle(beta, mach, gamma) - theta, *ends)


def oblique_shock(theta, mach, strong=False, gamma=GAMMA):
    """Jumps across an oblique shock; adds beta and the normal Mach number."""
    beta = wave_angle(theta, mach, strong, gamma)
    jump = normal_shock(mach * np.sin(beta), gamma)
    jump["normal"] = mach * np.sin(beta)
    jump["mach"] = jump["mach"] / np.sin(beta - theta)
    jump["beta"] = beta
    return jump


def prandtl_meyer(mach, gamma=GAMMA):
    """Prandtl-Meyer angle nu(M) [rad]: the turn that expands M = 1 to M."""
    root = np.sqrt((gamma + 1) / (gamma - 1))
    slope = np.sqrt(np.maximum(np.asarray(mach, dtype=float) ** 2 - 1, 0))
    return root * np.arctan(slope / root) - np.arctan(slope)


def mach_after_expansion(mach, theta, gamma=GAMMA):
    """Mach number after an isentropic turn; theta < 0 is a gradual compression."""
    target = prandtl_meyer(mach, gamma) + theta
    if not 0 <= target < prandtl_meyer(np.inf, gamma) - 1e-9:
        raise ValueError("the turn is too large for this Mach number")
    high = 2.0
    while prandtl_meyer(high, gamma) < target:
        high *= 2
    return brentq(lambda m: prandtl_meyer(m, gamma) - target, 1.0, high)


def pulse_speed(overpressure, gamma=GAMMA):
    """Gas speed [m/s] in a simple wave running into still air, from (p - p0)/p0."""
    ratio = (1 + overpressure) ** ((gamma - 1) / (2 * gamma))
    return 2 * SOUND_SPEED / (gamma - 1) * (ratio - 1)


def pulse(position):
    """Overpressure (p - p0)/p0 of the initial pulse: a single smooth hump."""
    inside = (position > 0) & (position < PULSE_LENGTH)
    return PULSE_PRESSURE * inside * np.sin(np.pi * position / PULSE_LENGTH) ** 2


def breaking_time(gamma=GAMMA):
    """Time [s] at which the front of the pulse first becomes vertical.

    A point of the wave travels at a + u = a0 + (gamma + 1) u / 2, so the wave
    breaks after 1 / max(-d(a + u)/dx).
    """
    x = np.linspace(0, PULSE_LENGTH, 20001)
    slope = np.gradient(0.5 * (gamma + 1) * pulse_speed(pulse(x), gamma), x)
    return -1 / slope.min()


def fan_mach(angle, mach, turn, gamma=GAMMA):
    """Mach number at polar angle(s) around a convex corner at the origin.

    Mach waves are straight rays, inclined at mu(M) to the local flow, which has
    been turned down by nu(M) - nu(M1).
    """
    last = mach_after_expansion(mach, turn, gamma)
    m = np.linspace(mach, last, 2000)
    turned = prandtl_meyer(m, gamma) - prandtl_meyer(mach, gamma)
    ray = np.arcsin(1 / m) - turned
    return np.interp(angle, ray[::-1], m[::-1])  # constant outside the fan


def plot_steepening():
    """A smooth pulse becomes a shock because its crest runs faster."""
    x = np.linspace(-0.4, 1.6, 2001) * PULSE_LENGTH
    lead = 0.5 * (GAMMA + 1) * pulse_speed(pulse(x))  # speed relative to a0
    end = breaking_time()
    fig, ax = plt.subplots(figsize=(9, 4))
    for part, color in ((0, C.aqua), (0.5, C.orange), (1, C.blue)):
        time = part * end
        label = f"after {1e3 * time:.1f} ms, {SOUND_SPEED * time:.1f} m of travel"
        label = label if part else "at the start"
        ax.plot(x + lead * time, 100 * pulse(x), color=color, label=label)
    ax.set(
        xlabel="distance ahead of a point moving at the speed of sound [m]",
        ylabel="overpressure [% of p]",
        xlim=(-0.2, 1.6),
        ylim=(0, 29),
        title="The crest catches up with the front",
    )
    ax.legend(loc="upper left", fontsize=11)
    return fig


def plot_jumps():
    """Static jumps, and the losses, against the upstream Mach number."""
    mach = np.linspace(1, 5, 300)
    jump = normal_shock(mach)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4))
    for key, color, name in (
        ("p", C.blue, r"pressure $p_2/p_1$"),
        ("T", C.orange, r"temperature $T_2/T_1$"),
        ("rho", C.aqua, r"density $\rho_2/\rho_1$"),
    ):
        left.semilogy(mach, jump[key], color=color, label=name)
    left.axhline(6, color=C.gray, lw=1, ls="--")
    left.text(1.05, 6.4, "density limit: 6", color=C.gray, size=11)
    left.set_yticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"])
    left.minorticks_off()
    left.set(ylim=(1, 60), title="Density saturates, the rest does not")
    left.legend(loc="upper left", fontsize=11)
    right.plot(mach, jump["p0"], color=C.red, label=r"total pressure $p_{02}/p_{01}$")
    right.plot(mach, jump["mach"], color=C.violet, label=r"Mach number behind $M_2$")
    right.set(ylim=(0, 1.05), title="Strong shocks waste total pressure")
    right.legend(loc="upper right", fontsize=11)
    for ax in (left, right):
        ax.set(xlabel=r"upstream Mach number $M_1$", xlim=(1, 5))
    fig.tight_layout()
    return fig


def plot_theta_beta_mach():
    """Wave angle against deflection for several Mach numbers."""
    fig, ax = plt.subplots(figsize=(8, 5.6))
    for mach, color in ((1.5, C.aqua), (2, C.blue), (3, C.orange), (5, C.violet)):
        limit, beta_limit = maximum_turning(mach)
        for ends, style in (
            ((np.arcsin(1 / mach), beta_limit), "-"),
            ((beta_limit, np.pi / 2), "--"),
        ):
            beta = np.linspace(*ends, 300)
            theta = np.degrees(turning_angle(beta, mach))
            ax.plot(theta, np.degrees(beta), style, color=color)
        ax.text(
            np.degrees(limit) + 0.6, np.degrees(beta_limit) - 6, f"M = {mach:g}",
            color=color, va="center",
        )  # fmt: skip
    machs = np.geomspace(1.02, 100, 80)
    crest = np.degrees([maximum_turning(m) for m in machs])
    ax.plot(*crest.T, ":", color=C.gray, lw=1.5)
    for strong, name, shift in (
        (False, "weak", (0.8, -3.6)),
        (True, "strong", (2, -12.7)),
    ):
        beta = np.degrees(wave_angle(TURN, 2.0, strong))
        ax.plot(10, beta, "o", color=C.blue, ms=8)
        ax.text(10 + shift[0], beta + shift[1], f"{name}: {beta:.1f}°", size=11)
    ax.set(
        xlabel=r"flow deflection $\theta$ [degrees]",
        ylabel=r"wave angle $\beta$ [degrees]",
        xlim=(0, 50),
        ylim=(0, 92),
        title="Two shocks for a small turn, none beyond the maximum",
    )
    return fig


def plot_corners():
    """Mach 2 air compressed by a 10-degree wedge and expanded by a corner."""
    x, y = np.meshgrid(np.linspace(-0.6, 1.6, 700), np.linspace(-0.4, 1.3, 600))
    angle = np.arctan2(y, x)
    levels = np.arange(0.4, 1.81, 0.1)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True, layout="constrained")
    shock = oblique_shock(TURN, MACH)
    last = mach_after_expansion(MACH, TURN)
    fan = fan_mach(angle, MACH, TURN)
    expanded = total_pressure(MACH) / total_pressure(fan)
    fields = (np.where(angle < shock["beta"], shock["p"], 1.0), expanded)
    walls = (np.tan(TURN), -np.tan(TURN))
    rays = (
        [(shock["beta"], C.red)],
        [(np.arcsin(1 / MACH), "white"), (np.arcsin(1 / last) - TURN, "white")],
    )
    titles = (
        f"Into the corner: a shock, p rises to {shock['p']:.2f}",
        f"Around the corner: a fan, p falls to {expanded.min():.2f}",
    )
    for ax, field, wall, lines, title in zip(
        axes, fields, walls, rays, titles, strict=True
    ):
        filled = ax.contourf(x, y, field, levels, cmap=BLUES, extend="max")
        for ray, color in lines:
            ax.plot([0, 3 * np.cos(ray)], [0, 3 * np.sin(ray)], color=color, lw=2)
        surface = np.maximum(x[0], 0) * wall
        ax.fill_between(x[0], surface, -1, color=C.light, zorder=3)
        ax.plot(x[0], surface, color=C.ink, lw=2, zorder=4)
        ax.set(xlabel="x", xlim=(-0.6, 1.6), ylim=(-0.4, 1.3), aspect="equal")
        ax.set_title(title, size=12)
        ax.grid(False)
    for start in np.arange(0.12, 1.3, 0.2):
        # Wedge: straight, with a kink where the streamline crosses the shock.
        kink = start / np.tan(shock["beta"])
        axes[0].plot(
            [-0.6, kink, 3], [start, start, start + (3 - kink) * np.tan(TURN)],
            color=C.orange, lw=1.3,
        )  # fmt: skip
        # Corner: follow the local flow direction with small midpoint steps.
        path = [(-0.6, start)]
        while path[-1][0] < 1.6:
            px, py = path[-1]
            for half in (0.5, 1.0):  # midpoint rule
                m = fan_mach(np.arctan2(py, px), MACH, TURN)
                slope = -np.tan(prandtl_meyer(m) - prandtl_meyer(MACH))
                px, py = (
                    path[-1][0] + half * 0.01,
                    path[-1][1] + half * 0.01 * slope,
                )
            path.append((px, py))
        axes[1].plot(*np.transpose(path), color=C.orange, lw=1.3)
    axes[0].set_ylabel("y")
    axes[0].text(-0.5, 0.99, "shock at 39.3°", color="white", size=12)
    axes[1].text(-0.4, -0.33, "wall turned down by 10°", size=12, zorder=5)
    axes[0].text(0.5, -0.3, "wedge of 10°", size=12, zorder=5)
    fig.colorbar(filled, ax=axes, label=r"pressure $p/p_1$", shrink=0.85)
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for mach in (1.2, 2.0, 3.0):
        jump = normal_shock(mach)
        print(
            f"M1 = {mach}: M2 = {jump['mach']:.4f}, p2/p1 = {jump['p']:.4f}, "
            f"T2/T1 = {jump['T']:.4f}, p02/p01 = {jump['p0']:.4f}"
        )
    print(f"theta_max at M = 2: {np.degrees(maximum_turning(2.0)[0]):.2f} degrees")
    figures = {
        "shock_steepening.png": plot_steepening(),
        "normal_shock_jumps.png": plot_jumps(),
        "theta_beta_mach.png": plot_theta_beta_mach(),
        "wedge_and_corner.png": plot_corners(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
