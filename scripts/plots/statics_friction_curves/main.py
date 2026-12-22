"""Coulomb friction regimes, the capstan equation and square-thread screw efficiency.

Panel (a) follows the friction force on a block pushed along a floor as the
push grows: friction matches the push up to mu_s N, then drops to mu_k N once
the block slides. Panel (b) plots the capstan ratio T2/T1 = exp(mu beta)
against wrap angle for several friction coefficients on a logarithmic axis.
Panel (c) plots the efficiency tan(lambda) / tan(lambda + phi) of a
square-threaded screw against lead angle, marks the maximum at
lambda = 45 deg - phi/2 and the self-locking limit lambda = phi. Further
figures treat a person climbing a ladder, a crate that slides or tips, and
the forces that drive a wedge in and pull it out.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

BLOCK_WEIGHT = 100.0  # N, normal force on a level floor
MU_STATIC = 0.5  # static coefficient for panel (a)
MU_KINETIC = 0.4  # kinetic coefficient for panel (a)
CAPSTAN_MU = (0.1, 0.2, 0.3, 0.5)  # belt-drum coefficients for panel (b)
MAX_TURNS = 3.0  # wrap angle range of panel (b), in full turns
SCREW_MU = (0.05, 0.1, 0.15, 0.25)  # thread coefficients for panel (c)
LADDER_LENGTH = 5.0  # m
LADDER_MASS = 20.0  # kg
CLIMBER_MASS = 80.0  # kg
GRAVITY = 9.81  # m/s^2
FLOOR_MU = 0.3  # illustrative coefficient between ladder foot and floor
CRATE_WEIGHT = 1000.0  # N
CRATE_WIDTH = 1.0  # m
CRATE_MU = 0.4
WEDGE_LOAD = 5.0  # kN
WEDGE_MU = 0.3


def friction_force(push, weight=BLOCK_WEIGHT, mu_s=MU_STATIC, mu_k=MU_KINETIC):
    """Friction force (N) on a block on a level floor for a horizontal push (N).

    The block stays at rest while the push, in either direction, is at most
    mu_s W and the friction equals the push; beyond that the block slides and
    friction is mu_k W. The sign is that of the push it opposes.
    """
    push = np.asarray(push, dtype=float)
    return np.where(np.abs(push) <= mu_s * weight, push, np.sign(push) * mu_k * weight)


def capstan_ratio(mu, wrap):
    """Tension ratio T2/T1 = exp(mu beta) at impending slip, wrap angle beta in rad."""
    return np.exp(mu * np.asarray(wrap))


def screw_efficiency(lead_angle, mu):
    """Efficiency of a square-threaded screw raising a load, lead angle in rad."""
    phi = np.arctan(mu)
    return np.tan(lead_angle) / np.tan(lead_angle + phi)


def ladder_forces(position, angle_deg):
    """Floor normal force and friction (N) of a ladder against a smooth wall.

    The climber stands at the fraction `position` of the length; the friction
    equals the push of the wall.
    """
    ladder, climber = LADDER_MASS * GRAVITY, CLIMBER_MASS * GRAVITY
    wall = (ladder / 2 + climber * position) / np.tan(np.radians(angle_deg))
    return ladder + climber, wall


def slip_position(angle_deg, mu=FLOOR_MU):
    """Fraction of the ladder a person can climb before the foot slips (may exceed 1)."""
    ladder, climber = LADDER_MASS, CLIMBER_MASS
    grip = mu * (ladder + climber) * np.tan(np.radians(angle_deg))
    return (grip - ladder / 2) / climber


def crate_limits(height, weight=CRATE_WEIGHT, width=CRATE_WIDTH, mu=CRATE_MU):
    """Push (N) at which a crate slides and at which it tips, pushed at `height` (m)."""
    return mu * weight, weight * width / (2 * height)


def wedge_forces(angle_deg, load=WEDGE_LOAD, mu=WEDGE_MU):
    """Force to drive a wedge under a load and force to pull it out (same unit as load).

    A negative second value means that the wedge slides out unless it is held.
    """
    phi, alpha = np.arctan(mu), np.radians(angle_deg)
    return load * (np.tan(alpha + phi) + mu), load * (np.tan(phi - alpha) + mu)


def arrow(ax, start, end, color, lw=2.6):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def make_figure():
    """Three panels: friction regimes, capstan curves, screw efficiency."""
    colors = (C.blue, C.aqua, C.orange, C.violet)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    ax = axes[0]
    push = np.linspace(0.0, 80.0, 801)
    f_max = MU_STATIC * BLOCK_WEIGHT
    rest = push <= f_max
    ax.plot(push[rest], friction_force(push[rest]), color=C.blue)
    ax.plot(push[~rest], friction_force(push[~rest]), color=C.orange)
    ax.plot([f_max] * 2, [MU_KINETIC * BLOCK_WEIGHT, f_max], ":", color=C.gray, lw=1.3)
    ax.plot(f_max, f_max, "o", color=C.ink, zorder=5)
    ax.text(f_max, f_max + 2.5, "about to move", ha="center")
    ax.text(20, 30, "at rest:\nas much as\nneeded", color=C.blue, ha="right")
    ax.text(66, 33, "sliding", color=C.orange, ha="center")
    ax.set(xlim=(0, 80), ylim=(0, 60), xlabel="push on the block [N]")
    ax.set(ylabel="friction force [N]", title="Friction answers the push")

    ax = axes[1]
    turns = np.linspace(0.0, MAX_TURNS, 301)
    for mu, color in zip(CAPSTAN_MU, colors, strict=True):
        ax.semilogy(turns, capstan_ratio(mu, 2 * np.pi * turns), color=color)
        ax.text(3.05, capstan_ratio(mu, 6 * np.pi), f"{mu}", color=color, va="center")
    example = capstan_ratio(0.3, 5 * np.pi)
    ax.plot(2.5, example, "o", color=C.ink, zorder=5)
    ax.text(2.45, example * 1.5, f"{example:.0f}", ha="right")
    ax.text(3.2, 2.9e4, r"$\mu$", size=14, ha="center")
    ax.set(xlim=(0, 3), ylim=(1, 2e4), xlabel="turns around the bollard")
    ax.set(ylabel="load held / pull of the hand", title="Every turn multiplies")

    ax = axes[2]
    lead = np.radians(np.linspace(0.05, 80.0, 1600))
    for mu, color in zip(SCREW_MU, colors, strict=True):
        phi = np.arctan(mu)
        valid = lead[lead + phi < np.pi / 2]
        eff = 100 * screw_efficiency(valid, mu)
        ax.plot(np.degrees(valid), eff, color=color, label=rf"$\mu$ = {mu}")
        locked = valid <= phi
        ax.plot(np.degrees(valid[locked]), eff[locked], color=color, lw=7, alpha=0.4)
    ax.axhline(50, color=C.gray, ls=":", lw=1.3)
    ax.set(xlim=(0, 80), ylim=(0, 100), xlabel="lead angle of the thread [deg]")
    ax.set(ylabel="efficiency when lifting [%]")
    ax.set_title("Self-locking (thick) costs over half")
    ax.legend(loc="lower center", fontsize=11)
    fig.tight_layout()
    return fig


def plot_ladder():
    """Forces on a ladder with a climber, and the friction needed against height."""
    angle, position = 65.0, 0.68
    t = np.radians(angle)
    foot, top = np.zeros(2), LADDER_LENGTH * np.array([np.cos(t), np.sin(t)])
    normal, friction = ladder_forces(position, angle)
    k = 0.0015  # m/N
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11, 4.9), width_ratios=[1, 1.25])
    ax.plot([-1.2, top[0]], [0, 0], color=C.gray, lw=2)
    ax.plot([top[0]] * 2, [0, 5.3], color=C.gray, lw=2)
    ax.plot(*np.array([foot, top]).T, color="#b98b57", lw=6, solid_capstyle="round")
    for fraction, mass, name in (
        (0.5, LADDER_MASS, "ladder"),
        (position, CLIMBER_MASS, "climber"),
    ):
        p = fraction * top
        f = mass * GRAVITY
        arrow(ax, p, p - [0, k * f], C.blue)
        if name == "ladder":
            ax.text(p[0] - 0.12, p[1] - 0.32, f"{f:.0f} N", color=C.blue, ha="right")
        else:
            ax.text(p[0] + 0.1, p[1] - 0.75, f"{f:.0f} N", color=C.blue)
    arrow(ax, (0, -k * normal), (0, 0), C.orange)
    ax.text(-0.12, -1.0, f"{normal:.0f} N", color=C.orange, ha="right")
    arrow(ax, (-k * friction, 0), (0, 0), C.red)
    ax.text(-1.15, 0.15, f"friction\n{friction:.0f} N", color=C.red)
    arrow(ax, top + [k * friction, 0], top, C.orange)
    ax.text(top[0] + 0.1, top[1] + 0.17, f"{friction:.0f} N", color=C.orange)
    ax.text(0.5, 0.15, f"${angle:.0f}^\\circ$", color=C.gray)
    ax.set(xlim=(-1.4, 3.1), ylim=(-1.6, 5.4), aspect="equal")
    ax.set_title("The foot is about to slip")
    ax.axis("off")

    s = np.linspace(0, 1, 101)
    for a, color in ((55, C.red), (65, C.orange), (75.5, C.blue)):
        n, f = ladder_forces(s, a)
        curve.plot(100 * s, f / n, color=color, label=f"ladder at {a}°")
        if slip_position(a) < 1:
            curve.plot(100 * slip_position(a), FLOOR_MU, "o", color=color, zorder=5)
    curve.axhline(FLOOR_MU, color=C.gray, ls="--", lw=1.5)
    curve.text(1, FLOOR_MU + 0.012, "what the floor can give", color=C.gray)
    curve.set(
        xlabel="height of the climber [% of the ladder]",
        ylabel="friction / normal force at the foot",
        title="Every rung asks for more friction",
        xlim=(0, 100),
        ylim=(0, 0.7),
    )
    curve.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_crate():
    """The normal force of a pushed crate wanders to its edge; slide-or-tip map."""
    fig, (ax, chart) = plt.subplots(1, 2, figsize=(11, 4.4), width_ratios=[1.3, 1])
    h, w, k = 1.5, CRATE_WIDTH, 0.0011
    slide, tip = crate_limits(h)
    for x0, push in ((0.0, 150.0), (3.0, tip)):
        ax.add_patch(Rectangle((x0, 0), w, 1.8, fc=C.light, ec=C.gray))
        arrow(ax, (x0 - k * push * 1.8, h), (x0, h), C.blue)
        ax.text(x0 - 0.1, h + 0.12, f"{push:.0f} N", color=C.blue, ha="right")
        arrow(ax, (x0 + w / 2, 0.95), (x0 + w / 2, 0.95 - 0.75), C.blue)
        ax.text(x0 + w / 2 + 0.07, 0.62, "weight", color=C.blue, size=10)
        n_x = x0 + w / 2 + push * h / CRATE_WEIGHT
        arrow(ax, (n_x, -0.85), (n_x, 0), C.orange)
        ax.text(n_x + 0.08, -0.7, "1000 N", color=C.orange)
        arrow(ax, (x0 + 0.05, -0.12), (x0 + 0.05 - k * push * 1.8, -0.12), C.red)
    ax.plot([-0.8, 5], [0, 0], color=C.gray, lw=1.5)
    ax.text(-0.75, -0.42, "friction", color=C.red)
    ax.set(xlim=(-0.9, 5.0), ylim=(-1.0, 2.0), aspect="equal")
    ax.set_title("The floor's push moves to the edge")
    ax.axis("off")
    ratio = np.linspace(0.4, 2.5, 200)
    limit = 1 / (2 * ratio)
    chart.fill_between(ratio, 0, limit, color=C.blue, alpha=0.15)
    chart.fill_between(ratio, limit, 1, color=C.red, alpha=0.15)
    chart.plot(ratio, limit, color=C.ink)
    chart.plot(h / w, CRATE_MU, "o", color=C.ink, zorder=5)
    chart.text(h / w + 0.06, CRATE_MU + 0.02, "the crate")
    chart.text(0.6, 0.25, "slides", color=C.blue)
    chart.text(1.7, 0.72, "tips", color=C.red)
    chart.set(
        xlabel="height of the push / width of the base",
        ylabel="friction coefficient",
        title="Good grip and a high push: it tips",
        xlim=(0.4, 2.5),
        ylim=(0, 1),
    )
    chart.grid(False)
    fig.tight_layout()
    return fig


def plot_wedge():
    """Force to drive a wedge in and to pull it out, against its angle."""
    alpha = np.linspace(0, 45, 200)
    drive, pull = wedge_forces(alpha)
    limit = 2 * np.degrees(np.arctan(WEDGE_MU))
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.plot(alpha, drive, color=C.blue, label="driving it in")
    ax.plot(alpha, pull, color=C.orange, label="pulling it out")
    ax.axhline(0, color=C.gray, lw=1)
    ax.axvspan(limit, 45, color=C.red, alpha=0.08)
    ax.text(limit + 0.7, 5.2, "shoots out\nby itself", color=C.red)
    ax.plot([10, 10], wedge_forces(10.0), "o", color=C.ink, zorder=5)
    ax.set(
        xlabel="wedge angle [deg]",
        ylabel="horizontal force [kN]",
        title=f"A wedge holds itself up to {limit:.0f}°",
        xlim=(0, 45),
        ylim=(-2, 11),
    )
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    print(
        f"block: slips at P = {MU_STATIC * BLOCK_WEIGHT:.0f} N, "
        f"then friction = {MU_KINETIC * BLOCK_WEIGHT:.0f} N"
    )
    for mu in CAPSTAN_MU:
        print(f"capstan mu = {mu}: T2/T1 = {capstan_ratio(mu, 2 * np.pi):.2f} per turn")
    for mu in SCREW_MU:
        phi = np.arctan(mu)
        best = np.pi / 4 - phi / 2
        print(
            f"screw mu = {mu}: phi = {np.degrees(phi):.2f} deg, "
            f"eta at lambda = phi: {screw_efficiency(phi, mu):.3f}, "
            f"max eta {screw_efficiency(best, mu):.3f} at {np.degrees(best):.1f} deg"
        )
    for a in (55, 65, 75.5):
        print(
            f"ladder at {a} deg: slips at {100 * slip_position(a):.0f}% of its length"
        )
    print("crate: slides at {:.0f} N, tips at {:.0f} N".format(*crate_limits(1.5)))
    print("wedge at 10 deg: in {:.2f} kN, out {:.2f} kN".format(*wedge_forces(10.0)))
    figures = {
        "ladder_climb.png": plot_ladder(),
        "statics_friction_curves.png": make_figure(),
        "slide_or_tip.png": plot_crate(),
        "wedge_forces.png": plot_wedge(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
