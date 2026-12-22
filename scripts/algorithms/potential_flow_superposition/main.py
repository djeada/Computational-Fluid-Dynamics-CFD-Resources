"""Build plane potential flows by superposition and conformal mapping.

Elementary solutions are added in complex form to give the flow past a cylinder with
and without circulation; the Joukowski map then turns the cylinder into an airfoil
whose circulation is fixed by the Kutta condition.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

B = 1.0  # Joukowski parameter: the trailing edge comes from zeta = B
CENTRE = -0.10 + 0.08j  # centre of the generating circle, sets thickness and camber
ALPHA = np.radians(6)  # angle of attack


def cylinder_potential(z, gamma=0.0, speed=1.0, radius=1.0):
    """Complex potential phi + i psi; gamma is positive counterclockwise."""
    return speed * (z + radius**2 / z) - 1j * gamma / (2 * np.pi) * np.log(z)


def cylinder_velocity(z, gamma=0.0, speed=1.0, radius=1.0):
    """Complex velocity u - iv, the derivative of cylinder_potential."""
    return speed * (1 - radius**2 / z**2) - 1j * gamma / (2 * np.pi * z)


def circle_radius(centre=CENTRE):
    return abs(B - centre)


def kutta_circulation(alpha=ALPHA, centre=CENTRE, speed=1.0):
    """Circulation that puts a stagnation point of the circle at zeta = B."""
    radius = circle_radius(centre)
    beta = np.arcsin(centre.imag / radius)
    return -4 * np.pi * speed * radius * np.sin(alpha + beta)


def joukowski(zeta):
    return zeta + B**2 / zeta


def airfoil_surface(theta, gamma, alpha=ALPHA, centre=CENTRE):
    """Points of the airfoil and pressure coefficient on them, for unit speed."""
    radius = circle_radius(centre)
    local = radius * np.exp(1j * (theta - alpha))  # turned so the stream is along x
    zeta = centre + local * np.exp(1j * alpha)
    velocity = np.abs(cylinder_velocity(local, gamma, 1.0, radius))
    velocity = velocity / np.abs(1 - B**2 / zeta**2)
    return joukowski(zeta), 1 - velocity**2


def airfoil_lift(alpha=ALPHA, centre=CENTRE):
    """Lift coefficient per chord from the Kutta-Joukowski theorem."""
    theta = np.linspace(0, 2 * np.pi, 20001)
    x = airfoil_surface(theta + 1e-5, 0.0, alpha, centre)[0].real
    return -2 * kutta_circulation(alpha, centre) / np.ptp(x)


def streamlines(ax, X, Y, psi, spacing, color=C.blue):
    limit = np.nanmax(np.abs(psi))
    count = int(limit / spacing)
    levels = spacing * np.arange(-count, count + 1)
    ax.contour(X, Y, psi, levels, colors=color, linewidths=1.2, linestyles="solid")


def clean(ax, title, limits):
    ax.set(title=title, aspect="equal", xticks=[], yticks=[])
    ax.set(xlim=limits[:2], ylim=limits[2:])
    ax.grid(False)


def plot_elements():
    x = np.linspace(-2, 2, 401) + 0.0013
    X, Y = np.meshgrid(x, x)
    z = X + 1j * Y
    cases = [
        ("Uniform stream", Y, 0.25),
        ("Source", None, None),
        ("Vortex", -np.log(np.abs(z)), 0.2),
        ("Doublet", (1 / z).imag, 0.25),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.4))
    for ax, (title, psi, spacing) in zip(axes, cases):
        if title == "Source":
            for angle in np.arange(16) * np.pi / 8:
                tip = 3 * np.exp(1j * angle)
                ax.plot([0, tip.real], [0, tip.imag], color=C.blue, lw=1.2)
        else:
            if title == "Doublet":
                psi = np.where(np.abs(z) < 0.18, np.nan, psi)
            streamlines(ax, X, Y, psi, spacing)
        if title != "Uniform stream":
            ax.plot(0, 0, "o", color=C.orange, ms=7)
        clean(ax, title, (-2, 2, -2, 2))
    fig.tight_layout()
    return fig


def plot_cylinder():
    x = np.linspace(-3.2, 3.2, 500)
    X, Y = np.meshgrid(x, np.linspace(-2.7, 2.7, 420))
    z = X + 1j * Y
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    names = ("no circulation", r"$\Gamma = -2\pi Ua$", r"$\Gamma = -4\pi Ua$")
    for ax, factor, name in zip(axes, (0, -2, -4), names):
        gamma = factor * np.pi
        psi = cylinder_potential(z, gamma).imag
        streamlines(ax, X, Y, np.where(np.abs(z) < 1, np.nan, psi), 0.3)
        ax.add_patch(plt.Circle((0, 0), 1, color=C.light, ec=C.ink))
        angle = np.arcsin(gamma / (4 * np.pi))
        for theta in (angle, np.pi - angle):
            ax.plot(np.cos(theta), np.sin(theta), "o", color=C.red, ms=7, zorder=5)
        clean(ax, name, (-3.2, 3.2, -2.7, 2.7))
    fig.tight_layout()
    return fig


def plot_airfoil():
    radius = circle_radius()
    r = radius * np.concatenate([np.linspace(1, 1.05, 30), np.linspace(1.06, 6, 300)])
    theta = np.linspace(0, 2 * np.pi, 721)
    Radius, Theta = np.meshgrid(r, theta)
    local = Radius * np.exp(1j * Theta)
    image = joukowski(CENTRE + local * np.exp(1j * ALPHA)) * np.exp(-1j * ALPHA)
    outline = joukowski(CENTRE + radius * np.exp(1j * theta)) * np.exp(-1j * ALPHA)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), width_ratios=(1, 1, 1))
    titles = ("No circulation", "Kutta condition")
    for ax, gamma, title in zip(axes, (0.0, kutta_circulation()), titles):
        psi = cylinder_potential(local, gamma, 1.0, radius).imag
        psi -= cylinder_potential(radius + 0j, gamma, 1.0, radius).imag
        streamlines(ax, image.real, image.imag, psi, 0.2)
        ax.fill(outline.real, outline.imag, color=C.light, ec=C.ink, zorder=4)
        clean(ax, title, (-2.6, 2.6, -1.9, 1.9))
    beta = np.arcsin(CENTRE.imag / radius)
    upper = np.linspace(-beta + 1e-3, np.pi - beta, 400)
    lower = np.linspace(np.pi - beta, 2 * np.pi - beta - 1e-3, 400)
    ax = axes[2]
    for angles, color, name in ((upper, C.blue, "upper"), (lower, C.orange, "lower")):
        z, cp = airfoil_surface(angles, kutta_circulation())
        ax.plot((z.real + 2) / 4, cp, color=color, label=f"{name} surface")
    ax.invert_yaxis()
    ax.set(xlabel="x/c", ylabel="$C_p$ (upwards negative)", title="Pressure")
    ax.legend(loc="upper right", fontsize=10)
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(f"Joukowski airfoil at 6 degrees: C_L = {airfoil_lift():.3f}")
    figures = {
        "potential_elementary_flows.png": plot_elements(),
        "potential_cylinder.png": plot_cylinder(),
        "potential_joukowski_airfoil.png": plot_airfoil(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
