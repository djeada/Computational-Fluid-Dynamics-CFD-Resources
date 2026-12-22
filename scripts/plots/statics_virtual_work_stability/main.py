"""Potential energy and stability of a spring-loaded two-bar linkage (snap-through).

Two rigid bars AB and BC of length L are pinned at A, joined by a pin at B, and
end in a roller C on a horizontal guide. A linear spring of stiffness k holds C
and is unstretched at the angle theta0. A downward load P acts at B. The
single generalized coordinate is the bar angle theta, and the total potential
energy is V = 2 k L^2 (cos theta - cos theta0)^2 + P L sin theta. Equilibria
are the stationary points dV/dtheta = 0 (the principle of virtual work) and
are stable where d^2V/dtheta^2 > 0. The load-angle path has a limit point at
cos theta* = cos(theta0)^(1/3), beyond which the linkage snaps through. Two
simpler systems lead up to it: a toggle clamp, whose clamping force follows
from virtual work, and a rigid bar on a torsional spring that buckles.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

BAR_LENGTH = 0.5  # L (m)
SPRING_STIFFNESS = 4000.0  # k (N/m)
THETA0 = np.radians(30.0)  # angle at which the spring is unstretched (rad)
LOAD_RATIOS = (0.0, 0.05, 0.09, 0.12)  # P / (k L) for the energy curves
TOGGLE_LINK = 0.2  # m, length of each link of the clamp
TOGGLE_PUSH = 200.0  # N on the knee
PIN_RADIUS = 0.010  # m
PIN_MU = 0.15  # friction coefficient in the pins (illustrative)
BAR_SPRING = 2000.0  # N m/rad, torsional spring under the rigid bar
BAR_HEIGHT = 1.0  # m
THETA_PLOT = np.radians(np.linspace(-55.0, 55.0, 2201))  # rad


def potential_energy(theta, load, k=SPRING_STIFFNESS, length=BAR_LENGTH, theta0=THETA0):
    """Total potential energy V (J): spring energy plus potential of the load P (N)."""
    stretch = 2.0 * length * (np.cos(theta) - np.cos(theta0))
    return 0.5 * k * stretch**2 + load * length * np.sin(theta)


def dv_dtheta(theta, load, k=SPRING_STIFFNESS, length=BAR_LENGTH, theta0=THETA0):
    """First derivative of V; its zeros are the equilibria (J/rad)."""
    c, s = np.cos(theta), np.sin(theta)
    return -4.0 * k * length**2 * (c - np.cos(theta0)) * s + load * length * c


def d2v_dtheta2(theta, load, k=SPRING_STIFFNESS, length=BAR_LENGTH, theta0=THETA0):
    """Second derivative of V; positive at a stable equilibrium (J/rad^2)."""
    c, s = np.cos(theta), np.sin(theta)
    return 4.0 * k * length**2 * (s**2 - c**2 + c * np.cos(theta0)) - load * length * s


def equilibrium_load(theta, k=SPRING_STIFFNESS, length=BAR_LENGTH, theta0=THETA0):
    """Load P (N) that holds the linkage at theta, from the virtual-work equation.

    delta U = (P L cos theta - F_s * 2 L sin theta) delta theta = 0 with the
    spring force F_s = 2 k L (cos theta - cos theta0) gives
    P = 4 k L (cos theta - cos theta0) tan theta.
    """
    return 4.0 * k * length * (np.cos(theta) - np.cos(theta0)) * np.tan(theta)


def limit_point(k=SPRING_STIFFNESS, length=BAR_LENGTH, theta0=THETA0):
    """Angle (rad) and load (N) at which dP/dtheta = 0: cos^3 theta* = cos theta0."""
    theta_star = np.arccos(np.cos(theta0) ** (1.0 / 3.0))
    return theta_star, 4.0 * k * length * np.sin(theta_star) ** 3


def equilibria(load, theta=THETA_PLOT, **params):
    """Roots of dV/dtheta on the grid, refined by bisection; returns (theta, stable)."""
    g = dv_dtheta(theta, load, **params)
    roots = [(t, d2v_dtheta2(t, load, **params) > 0) for t in theta[g == 0.0]]
    for i in np.flatnonzero(np.sign(g[:-1]) * np.sign(g[1:]) < 0):
        lo, hi = theta[i], theta[i + 1]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if np.sign(dv_dtheta(mid, load, **params)) == np.sign(
                dv_dtheta(lo, load, **params)
            ):
                lo = mid
            else:
                hi = mid
        root = 0.5 * (lo + hi)
        roots.append((root, d2v_dtheta2(root, load, **params) > 0))
    return sorted(roots)


def toggle_advantage(theta, mu=0.0, radius=PIN_RADIUS, length=TOGGLE_LINK):
    """Clamping force over push for a toggle at the angle theta (rad) of its links.

    Without friction virtual work gives 1/(2 tan theta). With friction in the
    pins the force in a link no longer runs through the pin centres but touches
    a friction circle of radius mu r at each end, on opposite sides, which
    turns its line by asin(2 mu r / length).
    """
    tilt = np.arcsin(2 * mu * radius / length)
    return 1 / (2 * np.tan(np.asarray(theta) + tilt))


def bar_load(theta, imperfection=0.0, kt=BAR_SPRING, height=BAR_HEIGHT):
    """Load (N) that holds a rigid bar on a torsional spring at the tilt theta (rad).

    The spring is unstressed at the tilt `imperfection`.
    """
    theta = np.asarray(theta, dtype=float)
    return kt * (theta - imperfection) / (height * np.sin(theta))


def bar_tilt(load, kt=BAR_SPRING, height=BAR_HEIGHT):
    """Positive tilt (rad) of the perfect bar beyond its critical load."""
    if load * height <= kt:
        return 0.0
    return brentq(lambda t: kt * t - load * height * np.sin(t), 1e-6, np.pi)


def arrow(ax, start, end, color, lw=2.6):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def zigzag(x0, x1, y, n=8, amplitude=0.03):
    """Coordinates of a spring drawn as a zigzag between x0 and x1 at height y."""
    x = np.linspace(x0, x1, 2 * n + 3)
    yy = np.full_like(x, y)
    yy[2:-2:2] += amplitude
    yy[3:-2:2] -= amplitude
    return x, yy


def draw_linkage(ax, theta, color, length=BAR_LENGTH):
    """Draw bars AB and BC at angle theta and return the joint coordinates."""
    a = np.array([0.0, 0.0])
    b = length * np.array([np.cos(theta), np.sin(theta)])
    c = np.array([2.0 * length * np.cos(theta), 0.0])
    ax.plot(*np.array([a, b, c]).T, "-o", color=color, lw=4, ms=7, mfc="white")
    return a, b, c


def make_figure():
    """The linkage, its potential energy for four loads, and the equilibrium path."""
    kl = SPRING_STIFFNESS * BAR_LENGTH
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), width_ratios=[1.05, 1.1, 1.1])
    ax = axes[0]
    wall = 2.0 * BAR_LENGTH * np.cos(THETA0) + 0.25
    draw_linkage(ax, THETA0, C.light)
    a, b, c = draw_linkage(ax, np.radians(20.0), C.blue)
    ax.plot(*zigzag(c[0] + 0.02, wall, 0.0), color=C.ink, lw=1.3)
    ax.plot([wall] * 2, [-0.1, 0.12], color=C.gray, lw=4)
    ax.plot([-0.08, wall], [-0.035] * 2, color=C.gray, lw=1)
    arrow(ax, b + [0, 0.24], b + [0, 0.02], C.orange)
    ax.text(b[0] + 0.03, b[1] + 0.19, "P", color=C.orange)
    ax.text(0.15, 0.012, r"$\theta$", color=C.blue)
    for name, p, dx, dy in (
        ("A", a, -0.02, -0.12),
        ("B", b, -0.03, -0.1),
        ("C", c, 0, -0.12),
    ):
        ax.text(p[0] + dx, p[1] + dy, name)
    ax.set(xlim=(-0.12, wall + 0.03), ylim=(-0.2, 0.55), aspect="equal")
    ax.set_title("A shallow arch of two bars")
    ax.axis("off")

    ax = axes[1]
    deg = np.degrees(THETA_PLOT)
    for ratio, color in zip(
        LOAD_RATIOS, (C.blue, C.aqua, C.orange, C.red), strict=True
    ):
        load = ratio * kl
        energy = potential_energy(THETA_PLOT, load)
        ax.plot(deg, energy, color=color, label=f"{load:.0f} N")
        for root, stable in equilibria(load):
            style = {"mfc": color if stable else "white", "mec": color, "mew": 2}
            ax.plot(
                np.degrees(root),
                potential_energy(root, load),
                "o",
                ms=8,
                zorder=5,
                **style,
            )
    ax.set(xlim=(-55, 55), ylim=(-85, 75), xlabel=r"bar angle $\theta$ [deg]")
    ax.set(ylabel="potential energy [J]", title="The upper valley disappears")
    ax.legend(loc="lower right", fontsize=11)

    ax = axes[2]
    theta = np.radians(np.linspace(-60.0, 60.0, 2401))
    load = equilibrium_load(theta)
    stable = d2v_dtheta2(theta, load) > 0
    deg = np.degrees(theta)
    ax.plot(deg, np.where(stable, load, np.nan), color=C.blue, lw=3, label="stable")
    ax.plot(deg, np.where(stable, np.nan, load), "--", color=C.red, label="unstable")
    theta_star, p_star = limit_point()
    jump = next(r for r, s in equilibria(p_star * 1.0001) if s and r < 0)
    arrow(ax, (np.degrees(theta_star), p_star), (np.degrees(jump), p_star), C.gray, 1.5)
    ax.plot(np.degrees(theta_star), p_star, "o", color=C.ink, ms=7, zorder=5)
    ax.text(np.degrees(theta_star) + 2, p_star + 18, f"{p_star:.0f} N")
    ax.text(-8, p_star + 18, "snap", ha="center", color=C.gray)
    ax.axhline(0, color=C.gray, lw=0.8)
    ax.set(xlim=(-55, 55), ylim=(-300, 400), xlabel=r"bar angle $\theta$ [deg]")
    ax.set(ylabel="load that holds this angle [N]", title="Past the summit it jumps")
    ax.legend(loc="lower left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_toggle():
    """A toggle clamp with its forces to scale, and its force ratio against angle."""
    fig, (ax, curve) = plt.subplots(1, 2, figsize=(11.5, 4.3), width_ratios=[1.2, 1])
    theta = np.radians(20.0)
    a, b, c = draw_linkage(ax, theta, C.gray, TOGGLE_LINK)
    k = 0.0003  # m/N
    force = TOGGLE_PUSH * float(toggle_advantage(theta))
    ax.add_patch(Rectangle((c[0], -0.02), 0.035, 0.04, fc=C.light, ec=C.gray))
    ax.plot([-0.02, c[0] + 0.06], [-0.022] * 2, color=C.gray, lw=1.5)
    arrow(ax, b + [0, k * TOGGLE_PUSH + 0.004], b + [0, 0.004], C.blue)
    ax.text(b[0] + 0.008, b[1] + 0.045, "200 N", color=C.blue)
    x = c[0] + 0.037
    arrow(ax, (x + k * force, 0), (x, 0), C.orange)
    ax.text(x + 0.005, 0.012, f"{force:.0f} N", color=C.orange)
    ax.text(0.035, 0.002, r"$20^\circ$", color=C.gray, size=11)
    arrow(ax, b + [-0.05, 0.03], b + [-0.05, 0], C.gray, 1.4)
    arrow(
        ax,
        (c[0] - 0.02, -0.04),
        (c[0] - 0.02 + 0.06 * np.tan(theta), -0.04),
        C.gray,
        1.4,
    )
    ax.text(b[0] - 0.058, b[1] + 0.015, "3 mm", color=C.gray, ha="right", va="center")
    ax.text(c[0] - 0.03, -0.045, "2.2 mm", color=C.gray, ha="right", va="center")
    ax.set(xlim=(-0.03, 0.52), ylim=(-0.07, 0.15), aspect="equal")
    ax.set_title("A small push, a large squeeze")
    ax.axis("off")
    deg = np.linspace(0.4, 30, 600)
    rad = np.radians(deg)
    curve.semilogy(deg, toggle_advantage(rad), color=C.blue, label="frictionless pins")
    curve.semilogy(
        deg, toggle_advantage(rad, PIN_MU), color=C.red, label="with pin friction"
    )
    curve.axhline(toggle_advantage(0.0, PIN_MU), color=C.gray, ls=":", lw=1.3)
    curve.text(29.5, 36, "ceiling set by friction: 33", color=C.gray, ha="right")
    curve.plot(5, toggle_advantage(np.radians(5)), "o", color=C.ink, zorder=5)
    curve.set(
        xlabel="angle of the links [deg]",
        ylabel="squeeze / push",
        title="Nearly straight links multiply",
        xlim=(0, 30),
        ylim=(0.7, 100),
        yticks=[1, 3, 10, 30, 100],
    )
    curve.yaxis.set_major_formatter("{x:.0f}")
    curve.yaxis.set_minor_formatter("")
    curve.legend(loc="upper right", bbox_to_anchor=(1, 0.8))
    fig.tight_layout()
    return fig


def plot_bar():
    """Energy of a bar on a torsional spring, and its equilibria against the load."""
    critical = BAR_SPRING / BAR_HEIGHT
    fig, (ax, path) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    theta = np.radians(np.linspace(-90, 90, 721))
    for ratio, color in ((0.75, C.blue), (1.0, C.aqua), (1.25, C.orange)):
        load = ratio * critical

        def energy(t, load=load):
            return BAR_SPRING * t**2 / 2 - load * BAR_HEIGHT * (1 - np.cos(t))

        ax.plot(np.degrees(theta), energy(theta), color=color, label=f"{load / 1e3} kN")
        tilt = bar_tilt(load)
        spots = [(0.0, ratio <= 1)] + ([(tilt, True), (-tilt, True)] if tilt else [])
        for t, stable in spots:
            ax.plot(
                np.degrees(t),
                energy(t),
                "o",
                ms=9,
                mec=color,
                mew=2,
                zorder=5,
                mfc=color if stable else "white",
            )
    ax.set(xlim=(-90, 90), ylim=(-200, 900), xticks=[-90, -45, 0, 45, 90])
    ax.set(xlabel="tilt of the bar [deg]", ylabel="potential energy [J]")
    ax.set_title("One valley splits into two")
    ax.legend(loc="upper center")

    t = np.radians(np.linspace(0.01, 90, 400))
    for sign in (1, -1):
        path.plot(sign * np.degrees(t), bar_load(t) / 1e3, color=C.blue, lw=3)
    path.plot([0, 0], [0, critical / 1e3], color=C.blue, lw=3, label="straight bar")
    path.plot([0, 0], [critical / 1e3, 3.4], "--", color=C.red, label="unstable")
    e = np.radians(2.0)
    t = np.linspace(e, np.pi / 2, 600)
    path.plot(np.degrees(t), bar_load(t, e) / 1e3, color=C.orange, label="bent by 2°")
    path.set(
        xlim=(-90, 90),
        ylim=(0, 3.4),
        xticks=[-90, -45, 0, 45, 90],
        xlabel="tilt of the bar [deg]",
        ylabel="load [kN]",
        title="A fork in the road at 2 kN",
    )
    path.legend(loc="lower left", fontsize=11)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()

    kl = SPRING_STIFFNESS * BAR_LENGTH
    theta_star, p_star = limit_point()
    print(
        f"limit point: theta* = {np.degrees(theta_star):.2f} deg, P* = {p_star:.1f} N "
        f"(P*/kL = {p_star / kl:.4f})"
    )
    for ratio in LOAD_RATIOS:
        found = ", ".join(
            f"{np.degrees(r):+.2f} deg ({'stable' if s else 'unstable'})"
            for r, s in equilibria(ratio * kl)
        )
        print(f"P/(kL) = {ratio:g}: {found}")
    for deg in (20, 5):
        t = np.radians(deg)
        print(
            f"toggle at {deg} deg: squeeze/push {toggle_advantage(t):.2f}, "
            f"with pin friction {toggle_advantage(t, PIN_MU):.2f}"
        )
    tilt = bar_tilt(1.25 * BAR_SPRING / BAR_HEIGHT)
    print(f"bar at 1.25 times its critical load: {np.degrees(tilt):.1f} deg")
    figures = {
        "toggle_clamp.png": plot_toggle(),
        "bar_bifurcation.png": plot_bar(),
        "statics_virtual_work_stability.png": make_figure(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
