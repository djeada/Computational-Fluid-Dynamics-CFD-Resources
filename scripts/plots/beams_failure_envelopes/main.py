"""Yield and fracture envelopes in the plane-stress principal-stress plane.

Panel (a) draws the Tresca hexagon and the von Mises ellipse for a ductile
steel, panel (b) the maximum-normal-stress rectangle and the Coulomb-Mohr
envelope for a brittle grey cast iron whose compressive strength is several
times its tensile strength. Three load points are plotted in each panel, each
with the radial load line from the origin to the envelope; the safety factor
of a criterion is the ratio of the distance to the envelope to the distance
to the point, so it is printed for every point and criterion. Two more figures show
the stress in a column loaded off centre, with the kern of its section, and the
stresses around the surface of a bent and twisted shaft.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

SIGMA_Y = 250.0e6  # yield strength of the ductile steel (Pa)
S_UT = 214.0e6  # ultimate tensile strength of grey cast iron, ASTM class 30 (Pa)
S_UC = 752.0e6  # ultimate compressive strength of the same iron (Pa)

MPA = 1.0e6
COLUMN = 300.0  # side of the square column in the kern figure (mm)
# (label, sigma_1, sigma_2) in Pa; sigma_3 = 0 in plane stress.
DUCTILE_POINTS = [
    ("A: shaft, bending + torsion", 107.7 * MPA, -9.9 * MPA),
    ("B: pressure vessel with axial load", 100.0 * MPA, 64.9 * MPA),
    ("C: pure shear, tau = 120 MPa", 120.0 * MPA, -120.0 * MPA),
]
BRITTLE_POINTS = [
    ("D: uniaxial tension 100 MPa", 100.0 * MPA, 0.0),
    ("E: pure shear, tau = 120 MPa", 120.0 * MPA, -120.0 * MPA),
    ("F: 50 MPa tension, 400 MPa compression", 50.0 * MPA, -400.0 * MPA),
]


def von_mises(s1, s2):
    """Von Mises equivalent stress in plane stress (Pa)."""
    return np.sqrt(s1**2 - s1 * s2 + s2**2)


def tresca(s1, s2):
    """Twice the absolute maximum shear stress, including sigma_3 = 0 (Pa)."""
    return np.maximum.reduce([np.abs(s1), np.abs(s2), np.abs(s1 - s2)])


def safety_von_mises(s1, s2, sy=SIGMA_Y):
    return sy / von_mises(s1, s2)


def safety_tresca(s1, s2, sy=SIGMA_Y):
    return sy / tresca(s1, s2)


def safety_max_normal(s1, s2, sut=S_UT, suc=S_UC):
    """Maximum-normal-stress (Rankine) safety factor for a brittle material."""
    limits = []
    for s in (s1, s2):
        if s > 0:
            limits.append(sut / s)
        elif s < 0:
            limits.append(suc / -s)
    return min(limits)


def safety_coulomb_mohr(s1, s2, sut=S_UT, suc=S_UC):
    """Brittle Coulomb-Mohr safety factor; s1 and s2 in any order."""
    sa, sb = max(s1, s2), min(s1, s2)
    if sb >= 0:
        return sut / sa
    if sa <= 0:
        return suc / -sb
    return 1.0 / (sa / sut - sb / suc)


def envelope_point(safety, s1, s2):
    """Point where the radial load line through (s1, s2) meets the envelope."""
    n = safety(s1, s2)
    return n * s1, n * s2


def eccentric_stress(y, z, load, e_y, e_z, height=COLUMN, width=COLUMN):
    """Normal stress (tension positive) in a rectangle pressed at (e_y, e_z).

    y runs along `height`, z along `width`; the load is a compressive force.
    """
    r_z2, r_y2 = height**2 / 12, width**2 / 12
    return -load / (height * width) * (1 + e_y * y / r_z2 + e_z * z / r_y2)


def inside_kern(e_y, e_z, height=COLUMN, width=COLUMN):
    """True if a compressive load at (e_y, e_z) leaves no tension in the rectangle."""
    return 6 * abs(e_y) / height + 6 * abs(e_z) / width <= 1


def shaft_stresses(moment, torque, diameter):
    """Return (bending, shear) stress at the outer fibre of a solid shaft."""
    section = np.pi * diameter**3 / 32
    return moment / section, torque / (2 * section)


def principal_plane(sx, sy, txy):
    """Return the two in-plane principal stresses, the larger first."""
    centre, radius = (sx + sy) / 2, np.hypot((sx - sy) / 2, txy)
    return centre + radius, centre - radius


def plot_points(ax, points, criteria, corner):
    """Draw load points, their radial lines and the crossings with the envelopes."""
    lines = []
    for (label, s1, s2), color in zip(points, (C.aqua, C.red, C.violet), strict=True):
        factors = [safety(s1, s2) for _, safety, _ in criteria]
        reach = max(factors) / MPA
        ax.plot([0, reach * s1], [0, reach * s2], ":", color=color, lw=1.5)
        for _, safety, edge in criteria:
            e1, e2 = envelope_point(safety, s1, s2)
            ax.plot(e1 / MPA, e2 / MPA, "o", mfc="white", mec=edge, mew=2, ms=8)
        ax.plot(s1 / MPA, s2 / MPA, "o", color=color, ms=9)
        ax.annotate(
            label[0],
            (s1 / MPA, s2 / MPA),
            (-6, 8),
            textcoords="offset points",
            ha="right",
            color=color,
            weight="bold",
        )
        lines.append(f"{label[0]}: " + " or ".join(f"{n:.2f}" for n in factors))
    ax.text(*corner, "\n".join(lines), transform=ax.transAxes, va="bottom")


def ductile_panel(ax):
    """Tresca hexagon and von Mises ellipse."""
    sy = SIGMA_Y / MPA
    hexagon = np.array(
        [[sy, 0], [sy, sy], [0, sy], [-sy, 0], [-sy, -sy], [0, -sy], [sy, 0]]
    )
    ax.plot(*hexagon.T, color=C.blue, label="Tresca")
    # The ellipse s1^2 - s1 s2 + s2^2 = sy^2 along its principal axes.
    t = np.linspace(0, 2 * np.pi, 400)
    u, v = np.sqrt(2) * sy * np.cos(t), np.sqrt(2 / 3) * sy * np.sin(t)
    ellipse = (u - v) / np.sqrt(2), (u + v) / np.sqrt(2)
    ax.plot(*ellipse, color=C.orange, label="von Mises")
    criteria = [("T", safety_tresca, C.blue), ("vM", safety_von_mises, C.orange)]
    plot_points(ax, DUCTILE_POINTS, criteria, (0.7, 0.03))
    ax.set(xlim=(-1.35 * sy, 1.35 * sy), ylim=(-1.35 * sy, 1.35 * sy))
    ax.set_title(f"Steel yields, $\\sigma_Y$ = {sy:.0f} MPa")


def brittle_panel(ax):
    """Maximum normal stress rectangle and Coulomb-Mohr envelope."""
    t, c = S_UT / MPA, S_UC / MPA
    rect = np.array([[t, t], [-c, t], [-c, -c], [t, -c], [t, t]])
    ax.plot(*rect.T, color=C.blue, label="largest normal stress")
    mohr = np.array([[t, t], [t, 0], [0, -c], [-c, -c], [-c, 0], [0, t], [t, t]])
    ax.plot(*mohr.T, color=C.orange, label="Coulomb-Mohr")
    criteria = [
        ("MNS", safety_max_normal, C.blue),
        ("CM", safety_coulomb_mohr, C.orange),
    ]
    plot_points(ax, BRITTLE_POINTS, criteria, (0.12, 0.2))
    ax.set(xlim=(-1.1 * c, 1.7 * t), ylim=(-1.1 * c, 1.7 * t))
    ax.set_title(f"Grey iron breaks, {t:.0f} and {c:.0f} MPa")


def make_figure():
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.4))
    ductile_panel(axes[0])
    brittle_panel(axes[1])
    for ax in axes:
        ax.axhline(0, color=C.gray, lw=1)
        ax.axvline(0, color=C.gray, lw=1)
        ax.set_aspect("equal")
        ax.set(xlabel=r"$\sigma_1$ [MPa]", ylabel=r"$\sigma_2$ [MPa]")
        ax.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_kern(load=500e3):
    """Stress in a square column for two positions of the load."""
    half = COLUMN / 2
    grid = np.linspace(-half, half, 201)
    yy, zz = np.meshgrid(grid, grid)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), layout="constrained")
    for ax, (e_y, e_z), title in zip(
        axes, ((40.0, 0.0), (30.0, 25.0)), ("Compressed everywhere", "One corner opens")
    ):
        stress = eccentric_stress(yy, zz, load, e_y, e_z)
        levels = np.linspace(-12, 12, 25)
        filled = ax.contourf(yy, zz, stress, levels, cmap="RdBu_r")
        if stress.max() > 0:
            ax.contour(yy, zz, stress, [0], colors=C.red, linewidths=2)
        k = COLUMN / 6
        ax.plot([k, 0, -k, 0, k], [0, k, 0, -k, 0], color=C.ink, lw=2)
        ax.plot(e_y, e_z, "o", color=C.orange, ms=11, mec=C.ink)
        ax.annotate(
            f"{stress.max():.2f} MPa",
            (-half, -half),
            (8, 8),
            textcoords="offset points",
            color=C.red if stress.max() > 0 else C.ink,
        )
        ax.text(half - 6, half - 18, f"{stress.min():.1f} MPa", ha="right")
        ax.set(aspect="equal", xlabel="y [mm]", ylabel="z [mm]", title=title)
        ax.grid(False)
    fig.colorbar(filled, ax=axes, label="stress [MPa], tension positive", shrink=0.8)
    return fig


def plot_shaft(moment=1.2e6, torque=0.8e6, diameter=50.0):
    """Stresses around the surface of a bent and twisted shaft (N and mm)."""
    bending, shear = shaft_stresses(moment, torque, diameter)
    angle = np.linspace(0, 360, 361)
    sigma = bending * np.cos(np.radians(angle))
    fig, ax = plt.subplots(figsize=(9, 4.4))
    ax.plot(angle, sigma, color=C.blue, label="bending")
    ax.plot(angle, np.full_like(angle, shear), color=C.orange, label="torsion")
    equivalent = np.sqrt(sigma**2 + 3 * shear**2)
    ax.plot(angle, equivalent, color=C.violet, lw=3, label="von Mises")
    ax.axhline(0, color=C.gray, lw=1)
    ax.text(8, equivalent[0] + 5, f"{equivalent[0]:.0f} MPa", color=C.violet)
    ax.text(180, equivalent[90] - 13, f"{equivalent[90]:.0f} MPa", color=C.violet)
    ax.set(
        xlabel="position on the surface, from the most stretched fibre [degrees]",
        ylabel="stress [MPa]",
        xlim=(0, 360),
        ylim=(-110, 165),
        xticks=range(0, 361, 45),
        title="Twice per turn the surface is stressed most",
    )
    ax.legend(ncol=3, loc="upper center")
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    for label, s1, s2 in DUCTILE_POINTS:
        print(
            f"{label}: von Mises {von_mises(s1, s2) / MPA:.1f} MPa, "
            f"n_vM = {safety_von_mises(s1, s2):.3f}, n_Tresca = {safety_tresca(s1, s2):.3f}"
        )
    for label, s1, s2 in BRITTLE_POINTS:
        print(
            f"{label}: n_maxnormal = {safety_max_normal(s1, s2):.3f}, "
            f"n_CoulombMohr = {safety_coulomb_mohr(s1, s2):.3f}"
        )
    figures = {
        "beams_failure_envelopes.png": make_figure(),
        "beams_kern.png": plot_kern(),
        "beams_shaft_surface.png": plot_shaft(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
