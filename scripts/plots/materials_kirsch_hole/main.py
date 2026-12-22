"""Plot the Kirsch stress field around a circular hole in a plate under uniaxial tension.

An infinite elastic plate with a hole of radius a carries a remote stress
sigma_inf along x. The closed-form Kirsch (1898) solution gives the polar
stress components everywhere; the hoop stress at the hole edge reaches
3 sigma_inf at theta = 90 deg (stress concentration factor K_t = 3) and
-sigma_inf at theta = 0. The figure shows the hoop-stress field, the decay
of sigma_xx along the ligament x = 0, and the hoop stress around the hole edge.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import BLUES, C, use_note_style

RADIUS = 1.0  # hole radius a (any length unit; results depend on r/a only)
SIGMA_INF = 1.0  # remote tensile stress along x (results are scaled by it)
EXTENT = 4.0  # half-width of the plotted field in hole radii
GRID = 401  # points per direction of the field plot


def kirsch_polar(r, theta, a=RADIUS, sigma=SIGMA_INF):
    """Return (sigma_rr, sigma_tt, tau_rt) at polar coordinates (r, theta), r >= a."""
    q2 = (a / r) ** 2
    q4 = q2**2
    c2, s2 = np.cos(2.0 * theta), np.sin(2.0 * theta)
    s_rr = 0.5 * sigma * (1.0 - q2) + 0.5 * sigma * (1.0 - 4.0 * q2 + 3.0 * q4) * c2
    s_tt = 0.5 * sigma * (1.0 + q2) - 0.5 * sigma * (1.0 + 3.0 * q4) * c2
    t_rt = -0.5 * sigma * (1.0 + 2.0 * q2 - 3.0 * q4) * s2
    return s_rr, s_tt, t_rt


def kirsch_cartesian(x, y, a=RADIUS, sigma=SIGMA_INF):
    """Return (sigma_xx, sigma_yy, tau_xy) at Cartesian points outside the hole."""
    r = np.hypot(x, y)
    theta = np.arctan2(y, x)
    s_rr, s_tt, t_rt = kirsch_polar(r, theta, a, sigma)
    c, s = np.cos(theta), np.sin(theta)
    s_xx = s_rr * c**2 + s_tt * s**2 - 2.0 * t_rt * s * c
    s_yy = s_rr * s**2 + s_tt * c**2 + 2.0 * t_rt * s * c
    t_xy = (s_rr - s_tt) * s * c + t_rt * (c**2 - s**2)
    return s_xx, s_yy, t_xy


def ligament_stress(r_over_a):
    """Return sigma_xx / sigma_inf on the line x = 0 at distance r/a from the centre."""
    q2 = 1.0 / np.asarray(r_over_a, dtype=float) ** 2
    return 1.0 + 0.5 * q2 + 1.5 * q2**2


def principal_direction(x, y):
    """Unit vector of the largest in-plane principal stress, pointing towards +x."""
    s_xx, s_yy, t_xy = kirsch_cartesian(x, y)
    angle = 0.5 * np.arctan2(2.0 * t_xy, s_xx - s_yy)
    return np.cos(angle), np.sin(angle)


def trace_trajectory(y0, step=0.02):
    """Follow the largest principal stress from (-EXTENT, y0) to x = EXTENT."""
    points = [np.array([-EXTENT, y0]) * RADIUS]
    while points[-1][0] < EXTENT * RADIUS and len(points) < 2000:
        p = points[-1]
        middle = p + 0.5 * step * RADIUS * np.array(principal_direction(*p))
        points.append(p + step * RADIUS * np.array(principal_direction(*middle)))
    return np.array(points).T


def plot_trajectories():
    """Tension trajectories around the hole over the horizontal stress."""
    x = np.linspace(-EXTENT, EXTENT, GRID) * RADIUS
    xx, yy = np.meshgrid(x, 0.75 * x)
    r = np.hypot(xx, yy)
    safe = np.where(r >= RADIUS, xx, RADIUS)
    s_xx = kirsch_cartesian(safe, yy)[0] / SIGMA_INF
    s_xx = np.where(r >= RADIUS, s_xx, np.nan)
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    levels = np.linspace(0, 3, 13)
    filled = ax.contourf(xx, yy, s_xx, levels, cmap=BLUES, extend="min")
    fig.colorbar(
        filled, ax=ax, label=r"$\sigma_{xx}/\sigma_\infty$", ticks=[0, 1, 2, 3]
    )
    for y0 in np.arange(0.25, 3.0, 0.5):
        for sign in (1, -1):
            ax.plot(*trace_trajectory(sign * y0), color=C.orange, lw=1.3)
    ax.add_patch(Circle((0, 0), RADIUS, facecolor="white", edgecolor=C.ink))
    for sign in (1, -1):
        for y0 in (-2, 0, 2):
            start = (sign * 4.15, y0)
            style = {"arrowstyle": "-|>", "color": C.ink, "lw": 1.6}
            ax.annotate("", (sign * 4.85, y0), start, arrowprops=style)
    ax.set(
        aspect="equal",
        xlim=(-4.9, 4.9),
        ylim=(-3, 3),
        xlabel="$x/a$",
        ylabel="$y/a$",
        title="The pull has to squeeze past the hole",
    )
    ax.grid(False)
    return fig


def make_figure():
    """Stress across the ligament, and hoop stress around the edge of the hole."""
    fig, (line, edge) = plt.subplots(1, 2, figsize=(11, 4.4))
    r_line = np.linspace(1.0, 6.0, 400)
    line.plot(r_line, ligament_stress(r_line))
    line.axhline(1.0, color=C.gray, lw=1, ls="--")
    line.text(5.95, 0.86, "far from the hole", color=C.gray, ha="right")
    for rr in (1.0, 2.0, 3.0, 5.0):
        value = ligament_stress(rr)
        line.plot(rr, value, "o", color=C.blue)
        line.annotate(f"{value:.2f}", (rr, value), (6, 6), textcoords="offset points")
    line.set(
        xlim=(0.9, 6),
        ylim=(0.7, 3.3),
        xlabel="distance from the centre of the hole $y/a$",
        ylabel=r"$\sigma_{xx}/\sigma_\infty$ on the line $x = 0$",
        title="Three times the stress, but only locally",
    )
    theta = np.linspace(0.0, np.pi, 361)
    _, s_edge, _ = kirsch_polar(RADIUS, theta)
    s_edge = s_edge / SIGMA_INF
    edge.plot(np.degrees(theta), s_edge)
    for sign, color in ((1, C.orange), (-1, C.aqua)):
        where = sign * s_edge > 0
        edge.fill_between(
            np.degrees(theta), s_edge, where=where, color=color, alpha=0.2
        )
    edge.axhline(0.0, color=C.gray, lw=1)
    edge.text(90, 1.1, "tension", ha="center", color=C.orange)
    edge.text(22, -0.85, "compression", color=C.aqua)
    edge.set(
        xlim=(0, 180),
        ylim=(-1.3, 3.3),
        xticks=range(0, 181, 30),
        xlabel="angle from the direction of the pull [degrees]",
        ylabel=r"$\sigma_{\theta\theta}/\sigma_\infty$ on the edge",
        title="Around the edge: from $-1$ to $+3$",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    _, s_top, _ = kirsch_polar(RADIUS, np.pi / 2.0)
    _, s_side, _ = kirsch_polar(RADIUS, 0.0)
    print(
        f"hoop stress at the hole edge: theta = 90 deg {s_top / SIGMA_INF:.3f}, "
        f"theta = 0 deg {s_side / SIGMA_INF:.3f} (times sigma_inf)"
    )
    for rr in (1.5, 2.0, 3.0, 5.0):
        print(
            f"sigma_xx/sigma_inf on x = 0 at y = {rr:.1f} a: {ligament_stress(rr):.4f}"
        )
    figures = {
        "materials_kirsch_hole.png": make_figure(),
        "materials_kirsch_trajectories.png": plot_trajectories(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
