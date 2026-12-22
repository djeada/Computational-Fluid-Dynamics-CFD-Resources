"""Plot torsional shear stress in solid, hollow, rectangular and thin-walled sections.

A solid 60 mm shaft and a hollow 70/50 mm shaft carry the same torque; the
shear stress grows linearly with radius, tau = T rho / J, and the hollow
shaft uses less material at a lower peak stress. The coefficients alpha and
beta of a solid rectangle (tau_max = T/(alpha a b^2), J_t = beta a b^3) are
computed from Saint-Venant's series solution, which also gives the stress field
of a twisted 50 x 25 mm bar. A thin-walled rectangular tube
with walls of different thickness carries a constant shear flow
q = T/(2 A_m), so by the Bredt-Batho formula the thinnest wall has the
highest stress. The last figure compares a closed tube with a slit one.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import BLUES, C, use_note_style

TORQUE_SHAFT = 3.0e3  # torque on both circular shafts (N m)
D_SOLID = 0.060  # solid shaft diameter (m)
D_OUTER, D_INNER = 0.070, 0.050  # hollow shaft diameters (m)

TORQUE_TUBE = 1.0e3  # torque on the thin-walled tube (N m)
TUBE_WIDTH, TUBE_HEIGHT = 0.100, 0.050  # median-line dimensions of the tube (m)
TUBE_WALLS = {"top": 3e-3, "bottom": 3e-3, "left": 5e-3, "right": 2e-3}  # (m)
SHEAR_MODULUS = 80e9  # steel (Pa)

SERIES_TERMS = 60  # odd terms in the rectangle series


def polar_moment(d_outer, d_inner=0.0):
    """Return the polar second moment of area J of a (hollow) circle (m^4)."""
    return np.pi * (d_outer**4 - d_inner**4) / 32.0


def shaft_shear(torque, rho, d_outer, d_inner=0.0):
    """Return tau = T rho / J (Pa) at radius rho inside the material."""
    return torque * np.asarray(rho) / polar_moment(d_outer, d_inner)


def rectangle_coefficients(aspect, terms=SERIES_TERMS):
    """Return (alpha, beta) for a solid a x b rectangle with aspect = a/b >= 1.

    tau_max = T / (alpha a b^2) at the middle of the long side and the
    torsion constant is J_t = beta a b^3, so the twist rate is T/(G J_t).
    From the series solution of Saint-Venant (Timoshenko and Goodier).
    """
    aspect = np.atleast_1d(np.asarray(aspect, dtype=float))[:, None]
    if np.any(aspect < 1):
        raise ValueError("aspect is the long side over the short side, at least 1")
    n = np.arange(1, 2 * terms, 2, dtype=float)[None, :]
    x = n * np.pi * aspect / 2.0
    beta = (
        1.0 - 192.0 / (np.pi**5 * aspect[:, 0]) * np.sum(np.tanh(x) / n**5, axis=1)
    ) / 3.0
    sech = 2.0 * np.exp(-x) / (1.0 + np.exp(-2.0 * x))
    k = 1.0 - 8.0 / np.pi**2 * np.sum(sech / n**2, axis=1)
    alpha = beta / k
    return alpha.squeeze(), beta.squeeze()


def tube_properties(
    torque=TORQUE_TUBE,
    width=TUBE_WIDTH,
    height=TUBE_HEIGHT,
    walls=TUBE_WALLS,
    shear_modulus=SHEAR_MODULUS,
):
    """Return shear flow q (N/m), wall stresses (Pa) and twist rate (rad/m)."""
    area = width * height
    q = torque / (2.0 * area)
    stresses = {name: q / t for name, t in walls.items()}
    lengths = {"top": width, "bottom": width, "left": height, "right": height}
    contour = sum(lengths[name] / t for name, t in walls.items())
    twist_rate = torque * contour / (4.0 * area**2 * shear_modulus)
    return q, stresses, twist_rate


def rectangle_stress(width, height, y, z, terms=SERIES_TERMS):
    """Return (phi, tau_xy, tau_xz) in a rectangle twisted at unit G * twist rate.

    phi is Prandtl's stress function, which solves phi_yy + phi_zz = -2 with
    phi = 0 on the edges. The section is |y| <= width/2, |z| <= height/2.
    """
    y, z = np.broadcast_arrays(np.asarray(y, float), np.asarray(z, float))
    n = np.arange(1, 2 * terms, 2)[:, None]
    k = n * np.pi / height
    shape, y, z = y.shape, y.ravel(), z.ravel()
    sign = np.where(n % 4 == 1, 1.0, -1.0)
    c = sign * 8.0 * height**2 / (np.pi * n) ** 3
    # cosh(k y)/cosh(k w/2) and its sinh counterpart, in a form that cannot overflow
    left, right = np.exp(k * (y - width / 2)), np.exp(-k * (y + width / 2))
    end = 1.0 + np.exp(-k * width)
    cosh, sinh = (left + right) / end, (left - right) / end
    phi = np.sum(c * (1 - cosh) * np.cos(k * z), axis=0)
    dphi_dz = -np.sum(c * k * (1 - cosh) * np.sin(k * z), axis=0)
    dphi_dy = -np.sum(c * k * sinh * np.cos(k * z), axis=0)
    return phi.reshape(shape), dphi_dz.reshape(shape), -dphi_dy.reshape(shape)


def ring_closed_and_slit(torque, radius, thickness):
    """Return (tau closed, J closed, tau slit, J slit) of a thin circular tube."""
    j_closed = 2 * np.pi * radius**3 * thickness
    j_slit = 2 * np.pi * radius * thickness**3 / 3
    tau_closed = torque / (2 * np.pi * radius**2 * thickness)
    return tau_closed, j_closed, torque * thickness / j_slit, j_slit


def make_figure():
    """Solid and hollow shaft under the same torque: sections and radial profile."""
    fig = plt.figure(figsize=(12.5, 4.6))
    sections, profile = fig.subplots(1, 2, width_ratios=[1.45, 1])
    shafts = ((-0.042, D_SOLID, 0.0, "solid 60 mm"), (0.042, D_OUTER, D_INNER, "tube"))
    for centre, d_o, d_i, _ in shafts:
        x = np.linspace(-d_o / 2, d_o / 2, 401)
        xx, yy = np.meshgrid(x, x)
        rho = np.hypot(xx, yy)
        tau = shaft_shear(TORQUE_SHAFT, rho, d_o, d_i) / 1e6
        tau = np.where((rho <= d_o / 2) & (rho >= d_i / 2), tau, np.nan)
        image = sections.pcolormesh(
            1e3 * (xx + centre), 1e3 * yy, tau, cmap=BLUES, vmin=0, vmax=72
        )
        for angle in np.linspace(0, 2 * np.pi, 10, endpoint=False):
            for part in (0.4, 0.88):
                if part * d_o < d_i:
                    continue
                rad = part * d_o / 2
                start = rad * np.array([np.cos(angle), np.sin(angle)])
                step = 0.0085 * part * np.array([-np.sin(angle), np.cos(angle)])
                offset = np.array([centre, 0])
                style = {"arrowstyle": "-|>", "color": C.orange, "lw": 1.6}
                sections.annotate(
                    "",
                    1e3 * (start + step + offset),
                    1e3 * (start - step + offset),
                    arrowprops=style,
                )
    fig.colorbar(image, ax=sections, label=r"shear stress $\tau$ [MPa]", shrink=0.8)
    sections.set(aspect="equal", xlabel="[mm]", ylabel="[mm]")
    sections.set_title(f"The same torque, {TORQUE_SHAFT / 1e3:.0f} kN m")
    sections.grid(False)
    for (_, d_o, d_i, _), color, name in zip(
        shafts, (C.blue, C.orange), ("solid, 60 mm", "tube, 70/50 mm")
    ):
        rho = np.linspace(d_i / 2, d_o / 2, 50)
        tau = shaft_shear(TORQUE_SHAFT, rho, d_o, d_i) / 1e6
        area = np.pi * (d_o**2 - d_i**2) / 4 * 1e6
        profile.plot(1e3 * rho, tau, color=color, label=f"{name}: {area:.0f} mm²")
        profile.plot([0, 1e3 * rho[-1]], [0, tau[-1]], ":", color=color, lw=1.2)
        profile.plot(1e3 * rho[-1], tau[-1], "o", color=color, ms=8)
        profile.annotate(
            f"{tau[-1]:.0f}",
            (1e3 * rho[-1], tau[-1]),
            (6, 4),
            textcoords="offset points",
        )
    profile.set(
        xlabel="distance from the axis [mm]",
        ylabel=r"shear stress $\tau$ [MPa]",
        xlim=(0, 40),
        ylim=(0, 95),
        title="Less material, less stress",
    )
    profile.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_rectangle(width=0.050, height=0.025, torque=500.0):
    """Shear stress in a twisted rectangular bar from Saint-Venant's series."""
    y = np.linspace(-width / 2, width / 2, 241)
    z = np.linspace(-height / 2, height / 2, 121)
    yy, zz = np.meshgrid(y, z)
    phi, t_y, t_z = rectangle_stress(width, height, yy, zz)
    _, beta = rectangle_coefficients(width / height)
    scale = torque / (float(beta) * width * height**3)  # G times the twist rate
    tau = scale * np.hypot(t_y, t_z) / 1e6
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.0), width_ratios=[1.6, 1])
    filled = left.contourf(1e3 * yy, 1e3 * zz, tau, np.linspace(0, 70, 15), cmap=BLUES)
    fig.colorbar(filled, ax=left, label=r"shear stress $\tau$ [MPa]", shrink=0.85)
    lines = phi.max() * np.array([0.1, 0.3, 0.5, 0.7, 0.9])
    left.contour(1e3 * yy, 1e3 * zz, phi, lines, colors=C.orange, linewidths=1.4)
    left.plot([0, 0], [12.5, -12.5], "o", color=C.red, ms=8, clip_on=False)
    left.set(
        aspect="equal",
        xlabel="[mm]",
        ylabel="[mm]",
        title="Corners carry nothing, long sides the most",
    )
    left.grid(False)
    for axis, half, color, label in (
        (y, width / 2, C.aqua, "towards the short side"),
        (z, height / 2, C.blue, "towards the long side"),
    ):
        s = np.linspace(0, half, 100)
        point = (s, 0 * s) if axis is y else (0 * s, s)
        _, a, b = rectangle_stress(width, height, *point)
        values = scale * np.hypot(a, b) / 1e6
        right.plot(1e3 * s, values, color=color, label=label)
        right.annotate(
            f"{values[-1]:.0f} MPa",
            (1e3 * half, values[-1]),
            (-4, 6),
            textcoords="offset points",
            ha="right",
            color=color,
        )
    right.set(
        xlabel="distance from the centre [mm]",
        ylabel=r"$\tau$ [MPa]",
        xlim=(0, 27),
        ylim=(0, 105),
        title="Closest side, highest stress",
    )
    right.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_open_closed(torque=1.0e3, radius=0.050, thickness=0.002):
    """Shear stress across the wall of a closed tube and of the same tube slit open."""
    tau_closed, _, tau_slit, _ = ring_closed_and_slit(torque, radius, thickness)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.0), width_ratios=[1, 1, 1.3])
    gap = np.radians(5)
    for ax, slit in zip(axes, (False, True)):
        ends = (gap, 2 * np.pi - gap) if slit else (0, 2 * np.pi)
        angle = np.linspace(*ends, 300)
        wall = 7.0  # drawn wall thickness [mm]; the real one is 2 mm
        for r in (50 - wall / 2, 50 + wall / 2):
            ax.plot(r * np.cos(angle), r * np.sin(angle), color=C.ink, lw=1.5)
        if slit:
            for a in ends:
                r = np.array([50 - wall / 2, 50 + wall / 2])
                ax.plot(r * np.cos(a), r * np.sin(a), color=C.ink, lw=1.5)
        flows = (
            ((52.0, 1, C.orange), (48.0, -1, C.orange)) if slit else ((50, 1, C.blue),)
        )
        for r, sense, color in flows:
            for a in np.radians(np.arange(30, 360, 60)):
                a0, a1 = a - sense * 0.2, a + sense * 0.2
                ax.annotate(
                    "",
                    (r * np.cos(a1), r * np.sin(a1)),
                    (r * np.cos(a0), r * np.sin(a0)),
                    arrowprops={"arrowstyle": "-|>", "color": color, "lw": 1.6},
                )
        value = tau_slit if slit else tau_closed
        ax.text(0, 0, f"{value / 1e6:.0f} MPa", ha="center", va="center", size=17)
        ax.set(aspect="equal", xlim=(-60, 60), ylim=(-60, 60))
        ax.set_title("slit open" if slit else "closed", loc="center")
        ax.axis("off")
    ratio = np.linspace(5, 50, 100)
    axes[2].semilogy(ratio, 3 * ratio**2, color=C.violet, label="twist")
    axes[2].semilogy(ratio, 3 * ratio, color=C.orange, label="stress")
    for value, color in ((3 * 25**2, C.violet), (3 * 25, C.orange)):
        axes[2].plot(25, value, "o", color=color, ms=8)
        axes[2].annotate(f"{value}", (25, value), (6, -16), textcoords="offset points")
    axes[2].set(
        xlabel="radius / wall thickness",
        ylabel="slit tube / closed tube",
        title="The price of a slit",
    )
    axes[2].legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for d_o, d_i, name in (
        (D_SOLID, 0.0, "solid 60 mm"),
        (D_OUTER, D_INNER, "hollow 70/50"),
    ):
        j = polar_moment(d_o, d_i)
        tau = shaft_shear(TORQUE_SHAFT, d_o / 2, d_o, d_i)
        print(
            f"{name}: J = {j * 1e12:.4g} mm^4, tau_max = {tau / 1e6:.2f} MPa, "
            f"area = {np.pi * (d_o**2 - d_i**2) / 4 * 1e6:.0f} mm^2"
        )
    for ratio in (1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0):
        alpha, beta = rectangle_coefficients(ratio)
        print(
            f"a/b = {ratio:4.1f}: alpha = {float(alpha):.4f}, beta = {float(beta):.4f}"
        )
    q, stresses, twist = tube_properties()
    text = ", ".join(f"{k} {v / 1e6:.1f}" for k, v in stresses.items())
    print(f"tube: q = {q:.0f} N/m, tau (MPa): {text}, twist rate = {twist:.3e} rad/m")
    tau_c, j_c, tau_s, j_s = ring_closed_and_slit(1e3, 0.05, 0.002)
    print(
        f"ring: closed {tau_c / 1e6:.1f} MPa, slit {tau_s / 1e6:.0f} MPa, "
        f"stiffness ratio {j_c / j_s:.0f}"
    )
    figures = {
        "materials_torsion_shear_distribution.png": make_figure(),
        "materials_torsion_rectangle.png": plot_rectangle(),
        "materials_torsion_open_closed.png": plot_open_closed(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
