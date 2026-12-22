"""The pressure inside droplets, and the shapes that surface tension and weight give them.

Three figures: a droplet and one of its halves with the forces that balance; the
Young-Laplace pressure jump against radius for a droplet and a soap bubble; and the
exact profiles of water drops of growing volume resting on a flat surface.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

G = 9.81  # [m/s^2]
SURFACE_TENSION = 0.0728  # N/m, water at about 20 degC
SOAP_SURFACE_TENSION = 0.025  # N/m, soapy water
WATER_DENSITY = 998.0  # kg/m^3
DROPLET_RADIUS = 1.0e-3  # m
ATMOSPHERIC_PRESSURE = 101325.0  # Pa
CONTACT_ANGLE = 100.0  # degrees, water on a waxy or plastic surface
VOLUMES = [1, 10, 100, 1000]  # drop volumes, microlitres


def laplace_pressure_jump(sigma, radius):
    """Return p_in - p_out (Pa) for a spherical interface of radius (m)."""
    return 2.0 * sigma / radius


def _march_drop(apex_radius, theta):
    """Profile from the top of a drop to the contact line, in capillary lengths.

    The curvature grows with the distance z below the top, where the pressure is
    higher: d(psi)/ds = 2/b + z - sin(psi)/r. The fourth unknown is the volume.
    """

    def rhs(s, y):
        r, z, psi, _ = y
        turn = np.sin(psi) / r if r > 1e-12 else 1 / apex_radius
        return [
            np.cos(psi), np.sin(psi), 2 / apex_radius + z - turn,
            np.pi * r**2 * np.sin(psi),
        ]  # fmt: skip

    def touches(s, y):
        return y[2] - theta

    touches.terminal = True
    span = (0, 50 * (1 + np.log1p(apex_radius)))
    return solve_ivp(
        rhs, span, [0, 0, 0, 0], events=touches, rtol=1e-9, atol=1e-13, max_step=0.5
    )


def sessile_drop(
    volume, theta_deg=CONTACT_ANGLE, sigma=SURFACE_TENSION, rho=WATER_DENSITY
):
    """Profile r, z [m] of a drop of ``volume`` [m^3] resting on the plane z = 0."""
    length = np.sqrt(sigma / (rho * G))
    theta, target = np.radians(theta_deg), volume / length**3
    ball = (3 * target / (4 * np.pi)) ** (1 / 3)
    log_b = brentq(
        lambda b: np.log(_march_drop(np.exp(b), theta).y[3, -1] / target),
        np.log(0.5 * ball), np.log(1e3 * ball + 1e3 * ball**4),
    )  # fmt: skip
    r, z, *_ = _march_drop(np.exp(log_b), theta).y
    return length * r, length * (z[-1] - z)


def draw_droplet(
    sigma=SURFACE_TENSION, radius=DROPLET_RADIUS, p_out=ATMOSPHERIC_PRESSURE
):
    """Draw a droplet and the balance of forces on its left half.

    The circles are drawn with unit radius; ``radius`` (m) is only used to
    evaluate the pressure jump.
    """
    jump = laplace_pressure_jump(sigma, radius)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.7))
    left.add_patch(plt.Circle((0, 0), 1, facecolor=BLUES(0.15), ec=C.blue, lw=2))
    left.annotate(
        "", (0.707, -0.707), (0, 0), arrowprops={"arrowstyle": "->", "color": C.gray}
    )
    left.text(0.42, -0.28, "R", color=C.gray, size=14)
    left.text(0, 0.35, rf"$p_{{in}} = p_{{out}} + {jump:.0f}$ Pa", ha="center", size=14)
    left.text(0, 1.18, rf"$p_{{out}} = {p_out / 1e3:.1f}$ kPa", ha="center", size=14)
    left.set_title(f"Water drop, R = {1e3 * radius:g} mm")

    angle = np.linspace(np.pi / 2, 3 * np.pi / 2, 100)
    right.fill(np.cos(angle), np.sin(angle), color=BLUES(0.15))
    right.plot(np.cos(angle), np.sin(angle), color=C.blue)
    right.add_patch(
        plt.matplotlib.patches.Ellipse((0, 0), 0.3, 2, facecolor=BLUES(0.3), ec=C.blue)
    )
    for y in (-0.6, -0.2, 0.2, 0.6):
        right.annotate(
            "", (0.02, y), (0.72, y),
            arrowprops={"arrowstyle": "-|>", "color": C.blue, "lw": 2},
        )  # fmt: skip
    for y in (-1, 1):
        right.annotate(
            "", (0.75, y), (0, y),
            arrowprops={"arrowstyle": "-|>", "color": C.orange, "lw": 2.5},
        )  # fmt: skip
    right.text(0.85, 1, r"rim: $\sigma\cdot 2\pi R$", color=C.orange, va="center")
    right.text(0.85, 0, r"face: $\Delta p\cdot\pi R^2$", color=C.blue, va="center")
    right.set_title("The forces on one half")
    for ax, xlim in ((left, (-1.5, 1.5)), (right, (-1.2, 2.1))):
        ax.set(xlim=xlim, ylim=(-1.3, 1.5), aspect="equal")
        ax.axis("off")
    fig.tight_layout()
    return fig


def plot_laplace_pressure():
    """Pressure jump against radius, from nanometres to centimetres."""
    radius = np.logspace(-8, -1.5, 100)
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.loglog(
        radius, laplace_pressure_jump(SURFACE_TENSION, radius), label="water drop"
    )
    ax.loglog(
        radius, 2 * laplace_pressure_jump(SOAP_SURFACE_TENSION, radius),
        label="soap bubble (two surfaces)",
    )  # fmt: skip
    ax.axhline(ATMOSPHERIC_PRESSURE, color=C.gray, ls="--", lw=1)
    ax.text(3e-2, 1.4e5, "one atmosphere", color=C.gray, ha="right")
    ax.set(
        xlabel="radius R [m]",
        ylabel=r"pressure jump $\Delta p$ [Pa]",
        title="The smaller the drop, the higher the pressure inside",
    )
    ax.legend(loc="lower left")
    return fig


def plot_drop_shapes(volumes=VOLUMES):
    """Drops of water on a surface with a contact angle of 100 degrees, to scale."""
    fig, ax = plt.subplots(figsize=(12, 3.8))
    centre, gap, limit = 0.0, 2.0, 0.0
    for volume in volumes:
        r, z = (1e3 * a for a in sessile_drop(volume * 1e-9))
        centre += r.max() + (gap if limit else 0)
        ax.fill_betweenx(z, centre - r, centre + r, color=BLUES(0.2), lw=0)
        ax.plot(np.r_[centre - r[::-1], centre + r], np.r_[z[::-1], z], color=C.blue)
        label = 0.4 * z[0] if volume >= 100 else z[0] + 0.35  # inside a large drop
        ax.text(centre, label, f"{volume} µL", ha="center", color=C.blue)
        limit = centre = centre + r.max()
    length = 1e3 * np.sqrt(SURFACE_TENSION / (WATER_DENSITY * G))
    height = 2 * length * np.sin(np.radians(CONTACT_ANGLE / 2))
    ax.axhline(height, color=C.orange, ls="--", lw=1.5)
    ax.text(0, height + 0.5, "thickness of a wide puddle", color=C.orange)
    ax.axhline(0, color=C.ink, lw=2)
    ax.set(
        aspect="equal",
        ylim=(-0.2, 6.5),
        xlim=(-1, limit + 1),
        xlabel="[mm]",
        ylabel="height [mm]",
        title="Small drops are round, large ones lie flat",
    )
    ax.grid(False)
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    figures = {
        "pressure_difference_across_spherical_droplet.png": draw_droplet(),
        "laplace_pressure.png": plot_laplace_pressure(),
        "drop_shapes.png": plot_drop_shapes(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
