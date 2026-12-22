"""Transform a 2D plane-stress state and draw Mohr's circle with its elements.

Given sigma_x, sigma_y and tau_xy, the script computes the stresses on a plane
rotated by an angle theta, the principal stresses and their directions, and
the maximum in-plane shear stress. The figure shows Mohr's circle with the
points X, Y, X' and the principal and maximum-shear points annotated, next to
the stress element in its original orientation, rotated by theta, aligned
with the principal directions, and aligned with the maximum-shear planes.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

SIGMA_X = 80.0  # normal stress on the x face (MPa, tension positive)
SIGMA_Y = -40.0  # normal stress on the y face (MPa)
TAU_XY = 50.0  # shear stress on the x face in +y direction (MPa)
THETA = 30.0  # rotation of the x' axis from x, counterclockwise (degrees)


def transform(sigma_x, sigma_y, tau_xy, theta):
    """Return (sigma_x', sigma_y', tau_x'y') on axes rotated by theta (rad)."""
    mean = 0.5 * (sigma_x + sigma_y)
    half_diff = 0.5 * (sigma_x - sigma_y)
    c, s = np.cos(2.0 * theta), np.sin(2.0 * theta)
    sx = mean + half_diff * c + tau_xy * s
    sy = mean - half_diff * c - tau_xy * s
    txy = -half_diff * s + tau_xy * c
    return sx, sy, txy


def circle(sigma_x, sigma_y, tau_xy):
    """Return the centre and radius of Mohr's circle."""
    centre = 0.5 * (sigma_x + sigma_y)
    radius = np.hypot(0.5 * (sigma_x - sigma_y), tau_xy)
    return centre, radius


def principal(sigma_x, sigma_y, tau_xy):
    """Return (sigma_1, sigma_2, theta_p) with theta_p the angle from x to sigma_1.

    sigma_1 >= sigma_2 are the in-plane principal stresses; theta_p lies in
    (-90, 90] degrees and is returned in radians.
    """
    centre, radius = circle(sigma_x, sigma_y, tau_xy)
    theta_p = 0.5 * np.arctan2(2.0 * tau_xy, sigma_x - sigma_y)
    return centre + radius, centre - radius, theta_p


def max_shear(sigma_x, sigma_y, tau_xy, sigma_z=0.0):
    """Return (in-plane maximum shear, its angle, absolute maximum shear).

    The angle theta_s = theta_p - 45 deg gives tau_x'y' = +tau_max on the x'
    face. The absolute maximum shear includes the out-of-plane principal
    stress sigma_z (zero for plane stress).
    """
    s1, s2, theta_p = principal(sigma_x, sigma_y, tau_xy)
    in_plane = 0.5 * (s1 - s2)
    all_three = (s1, s2, sigma_z)
    absolute = 0.5 * (max(all_three) - min(all_three))
    return in_plane, theta_p - np.pi / 4.0, absolute


def inclined_plane(sigma, theta):
    """Return (sigma_n, tau) on a cut through a bar in tension.

    theta (rad) is the angle between the normal of the cut and the bar axis. The
    inclined area is A/cos(theta), so the traction along the axis is sigma cos(theta).
    """
    traction = sigma * np.cos(theta)
    return traction * np.cos(theta), traction * np.sin(theta)


def arrow(ax, start, end, color, lw=2.0):
    """Draw a force arrow from start to end in data coordinates."""
    style = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 14}
    style |= {"shrinkA": 0, "shrinkB": 0}
    ax.annotate("", xy=end, xytext=start, arrowprops=style)


def plot_inclined_cut(sigma=100.0, theta_deg=40.0):
    """A bar in tension cut obliquely, and the stresses on the cut against its angle."""
    theta = np.radians(theta_deg)
    fig, (sketch, curve) = plt.subplots(
        1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [1.15, 1]}
    )
    shift = np.tan(theta)  # horizontal offset of the cut between bottom and top
    face = [(-3.2, -1), (shift, -1), (-shift, 1), (-3.2, 1)]
    sketch.add_patch(Polygon(face, facecolor=C.light, edgecolor=C.ink))
    n = np.array([np.cos(theta), np.sin(theta)])
    t = np.array([np.sin(theta), -np.cos(theta)])
    s_n, tau = inclined_plane(1.0, theta)
    scale = 2.6
    arrow(sketch, (0, 0), scale * np.cos(theta) * np.array([1, 0]), C.gray, 2.4)
    arrow(sketch, (0, 0), scale * s_n * n, C.blue, 2.4)
    arrow(sketch, (0, 0), scale * tau * t, C.orange, 2.4)
    corner = scale * np.cos(theta) * np.array([1, 0])
    for tip in (scale * s_n * n, scale * tau * t):
        sketch.plot(*np.array([tip, corner]).T, ":", color=C.gray, lw=1)
    arrow(sketch, (-3.3, 0), (-4.5, 0), C.gray, 2.4)
    sketch.text(-4.5, 0.25, "P", size=14)
    sketch.text(corner[0] + 0.1, 0, "P/A'", va="center", size=13, color=C.gray)
    sketch.text(*(scale * s_n * n + [0.1, 0.1]), r"$\sigma_n$", size=16, color=C.blue)
    sketch.text(*(scale * tau * t + [0.1, -0.3]), r"$\tau$", size=16, color=C.orange)
    sketch.set(xlim=(-4.7, 3.1), ylim=(-2, 2), aspect="equal")
    sketch.set_title(f"The left part of a bar, cut at {theta_deg:.0f}°")
    sketch.axis("off")

    angle = np.linspace(0, 90, 181)
    normal, shear = inclined_plane(sigma, np.radians(angle))
    curve.plot(angle, normal, color=C.blue)
    curve.plot(angle, shear, color=C.orange)
    curve.axvline(45, color=C.gray, lw=1, ls="--")
    curve.text(47, 75, r"normal stress $\sigma_n$", color=C.blue)
    curve.text(59, 47, r"shear stress $\tau$", color=C.orange)
    curve.set(
        xlabel="angle of the cut [degrees]",
        ylabel=r"stress on the cut [% of $P/A$]",
        xticks=range(0, 91, 15),
        ylim=(0, 105),
        title="Shear peaks at 45°, at half the tension",
    )
    fig.tight_layout()
    return fig


def draw_element(ax, theta, sx, sy, txy, scale, title):
    """Draw a square element rotated by theta with its face stresses."""
    e1 = np.array([np.cos(theta), np.sin(theta)])
    e2 = np.array([-np.sin(theta), np.cos(theta)])
    corners = [a * e1 + b * e2 for a, b in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
    ax.add_patch(Polygon(corners, facecolor="#f0f0f0", edgecolor=C.ink))
    for normal, sigma, color in ((e1, sx, C.blue), (e2, sy, C.orange)):
        if abs(sigma) <= 1e-9 * scale:
            continue
        length = 0.3 + 0.8 * abs(sigma) / scale
        for side in (1.0, -1.0):
            inner = 1.22 * side * normal
            outer = inner + length * side * normal
            arrow(ax, *((inner, outer) if sigma > 0 else (outer, inner)), color)
        ax.text(
            *(-outer + (0.3 + 0.3 * abs(normal[0])) * normal),
            f"{sigma:.1f}",
            ha="center",
            color=color,
        )
    if abs(txy) > 1e-9 * scale:
        # +tau acts along +e2 on the +e1 face and along +e1 on the +e2 face.
        half = np.sign(txy) * (0.3 + 0.5 * abs(txy) / scale)
        for normal, tangent in ((e1, e2), (e2, e1)):
            for side in (1.0, -1.0):
                mid = 1.11 * side * normal
                arrow(
                    ax,
                    mid - side * half * tangent,
                    mid + side * half * tangent,
                    C.violet,
                    1.6,
                )
        ax.text(0, 0, rf"$\tau$ = {txy:.1f}", ha="center", va="center", color=C.violet)
    ax.set(xlim=(-2.7, 2.7), ylim=(-2.7, 2.7), aspect="equal")
    ax.set_title(title, loc="center", fontsize=12)
    ax.set_axis_off()


def make_figure(sigma_x, sigma_y, tau_xy, theta):
    """Draw Mohr's circle and four stress elements."""
    centre, radius = circle(sigma_x, sigma_y, tau_xy)
    s1, s2, theta_p = principal(sigma_x, sigma_y, tau_xy)
    tau_max, theta_s, _ = max_shear(sigma_x, sigma_y, tau_xy)
    sxr, syr, txyr = transform(sigma_x, sigma_y, tau_xy, theta)

    fig = plt.figure(figsize=(13, 6.6))
    grid = fig.add_gridspec(2, 4, width_ratios=[1.25, 1.25, 1, 1])
    ax = fig.add_subplot(grid[:, :2])
    phi = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.plot(centre + radius * np.cos(phi), radius * np.sin(phi), color=C.ink, lw=1.5)
    ax.axhline(0.0, color=C.gray, lw=0.8)

    def point(s, t, color, label, offset, ha="left"):
        ax.plot(s, t, "o", color=color, ms=8, zorder=5)
        ax.annotate(
            label, (s, t), offset, textcoords="offset points", color=color, ha=ha
        )

    ax.plot([sigma_x, sigma_y], [tau_xy, -tau_xy], color=C.gray, lw=1.2, ls="--")
    point(sigma_x, tau_xy, C.blue, f"x face ({sigma_x:.0f}, {tau_xy:.0f})", (10, -8))
    point(
        sigma_y,
        -tau_xy,
        C.orange,
        f"y face ({sigma_y:.0f}, {-tau_xy:.0f})",
        (-10, 4),
        "right",
    )
    label = rf"plane at {np.degrees(theta):.0f}$^\circ$"
    point(sxr, txyr, C.violet, label, (10, 2))
    point(s1, 0.0, C.aqua, rf"$\sigma_1$ = {s1:.1f}", (8, 8))
    point(s2, 0.0, C.aqua, rf"$\sigma_2$ = {s2:.1f}", (-8, 8), "right")
    point(centre, radius, C.red, rf"$\tau_{{max}}$ = {tau_max:.1f}", (0, -20), "center")
    point(centre, 0.0, C.gray, f"C = {centre:.1f}", (6, 8))

    # The angle from CX to sigma_1. With tau plotted downward it has the same sense
    # on the screen as the rotation of the element.
    if radius > 0:
        start = np.arctan2(tau_xy, sigma_x - centre)
        arc = np.linspace(0, start, 60)
        ax.plot(
            centre + 0.3 * radius * np.cos(arc),
            0.3 * radius * np.sin(arc),
            color=C.aqua,
        )
        ax.text(
            centre + 0.36 * radius * np.cos(start / 2),
            0.36 * radius * np.sin(start / 2),
            rf"$2\theta_p$ = {2 * np.degrees(theta_p):.1f}$^\circ$",
            color=C.aqua,
            va="center",
        )
    pad = 0.5 * radius if radius > 0 else 1.0
    ax.set(
        xlim=(centre - radius - 1.5 * pad, centre + radius + 1.5 * pad),
        ylim=(radius + 0.6 * pad, -radius - 0.4 * pad),
        aspect="equal",
        xlabel=r"normal stress $\sigma$ [MPa]",
        ylabel=r"shear stress $\tau$ [MPa], positive downward",
        title="Every plane through the point is a point on the circle",
    )

    scale = max(abs(sigma_x), abs(sigma_y), abs(tau_xy), abs(s1), abs(s2), 1e-12)
    turned, along, across = np.degrees([theta, theta_p, theta_s])
    elements = [
        (0.0, sigma_x, sigma_y, tau_xy, "as given"),
        (theta, sxr, syr, txyr, f"turned by {turned:.0f}°"),
        (theta_p, s1, s2, 0.0, f"principal, {along:.1f}°"),
        (theta_s, centre, centre, tau_max, f"largest shear, {across:.1f}°"),
    ]
    for k, (angle, sx, sy, txy, title) in enumerate(elements):
        cell = fig.add_subplot(grid[k // 2, 2 + k % 2])
        draw_element(cell, angle, sx, sy, txy, scale, title)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    parser.add_argument("--sx", type=float, default=SIGMA_X, help="sigma_x in MPa")
    parser.add_argument("--sy", type=float, default=SIGMA_Y, help="sigma_y in MPa")
    parser.add_argument("--txy", type=float, default=TAU_XY, help="tau_xy in MPa")
    parser.add_argument(
        "--theta", type=float, default=THETA, help="rotation of the x' axis in degrees"
    )
    args = parser.parse_args(argv)
    use_note_style()
    theta = np.radians(args.theta)

    centre, radius = circle(args.sx, args.sy, args.txy)
    s1, s2, theta_p = principal(args.sx, args.sy, args.txy)
    tau_max, theta_s, tau_abs = max_shear(args.sx, args.sy, args.txy)
    sxr, syr, txyr = transform(args.sx, args.sy, args.txy, theta)
    print(f"centre C = {centre:.2f} MPa, radius R = {radius:.2f} MPa")
    print(
        f"sigma_1 = {s1:.2f} MPa, sigma_2 = {s2:.2f} MPa, "
        f"theta_p = {np.degrees(theta_p):.2f} deg"
    )
    print(
        f"tau_max in-plane = {tau_max:.2f} MPa at theta_s = "
        f"{np.degrees(theta_s):.2f} deg, absolute (sigma_3 = 0) = {tau_abs:.2f} MPa"
    )
    print(
        f"theta = {args.theta:.1f} deg: sigma_x' = {sxr:.2f}, sigma_y' = {syr:.2f}, "
        f"tau_x'y' = {txyr:.2f} MPa"
    )
    figures = {
        "materials_mohr_circle.png": make_figure(args.sx, args.sy, args.txy, theta),
        "materials_inclined_cut.png": plot_inclined_cut(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
