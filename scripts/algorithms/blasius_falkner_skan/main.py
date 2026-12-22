"""Solve the laminar boundary-layer equations by similarity and shooting.

The Falkner-Skan equation f''' + f f'' (m + 1)/2 + m (1 - f'^2) = 0 covers the flat
plate (m = 0, Blasius), accelerating flow (m > 0) and flow against a rising
pressure (m < 0) up to the separation limit.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import BLUES, C, use_note_style

U_INF = 10.0  # free-stream velocity [m/s]
NU = 1.5e-5  # kinematic viscosity of air [m^2/s]
ETA_MAX = 10.0  # far enough out to count as infinity
M_SEPARATION = -0.0904286  # smallest m with an attached solution


def march(shear, m=0.0):
    """March from the wall with f = f' = 0 and the guess f''(0) = shear."""

    def rhs(eta, y):
        f, df, ddf = y
        return [df, ddf, -0.5 * (m + 1) * f * ddf - m * (1 - df**2)]

    def runaway(eta, y):  # for m != 0 a wrong guess blows up; stop before it does
        return abs(y[1]) - 2.0

    runaway.terminal = True
    span, start = (0, ETA_MAX), [0, 0, shear]
    return solve_ivp(
        rhs, span, start, rtol=1e-10, atol=1e-12, events=runaway, dense_output=True
    )


def solve(m=0.0):
    """Find the wall shear f''(0) for which f' tends to 1, and return (shear, sol)."""
    low = 0.0 if m < 0 else 0.1
    shear = brentq(lambda s: march(s, m).y[1, -1] - 1.0, low, 2.0, xtol=1e-13)
    return shear, march(shear, m)


def thicknesses(sol):
    """Return delta_99, displacement and momentum thickness in units of eta."""

    def u(eta):
        return sol.sol(eta)[1]

    delta99 = brentq(lambda eta: u(eta) - 0.99, 1.0, 9.0)
    displacement = quad(lambda eta: 1 - u(eta), 0, ETA_MAX)[0]
    momentum = quad(lambda eta: u(eta) * (1 - u(eta)), 0, ETA_MAX)[0]
    return delta99, displacement, momentum


def plot_growth(sol):
    """Velocity over a half-metre plate, in millimetres above the surface."""
    delta99, displacement, _ = thicknesses(sol)
    x = np.linspace(1e-4, 0.5, 400)
    y = np.linspace(0, 8e-3, 300)
    X, Y = np.meshgrid(x, y)
    eta = np.minimum(Y * np.sqrt(U_INF / (NU * X)), ETA_MAX)
    u = sol.sol(eta.ravel())[1].reshape(eta.shape)
    fig, ax = plt.subplots(figsize=(9, 4.4))
    filled = ax.contourf(X, 1e3 * Y, u, np.linspace(0, 1, 11), cmap=BLUES, extend="max")
    fig.colorbar(filled, ax=ax, label=r"$u/U_\infty$")
    scale = 1e3 * np.sqrt(NU * x / U_INF)
    ax.plot(x, delta99 * scale, color=C.orange)
    ax.plot(x, displacement * scale, "--", color="white")
    ax.text(0.36, 4.35, r"$\delta_{99}$", color=C.orange, size=16)
    ax.text(0.36, 1.62, r"$\delta^*$", color="white", size=16)
    ax.set(
        xlabel="distance along the plate x [m]",
        ylabel="height y [mm]",
        title="Air at 10 m/s: half a metre long, four millimetres thick",
    )
    ax.grid(False)
    return fig


def plot_similarity(sol):
    """Three different profiles that collapse onto one curve."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True)
    eta = np.linspace(0, 8, 200)
    u = sol.sol(eta)[1]
    styles = zip((0.05, 0.2, 0.5), (C.blue, C.orange, C.aqua), ("o", "s", "^"))
    for k, (x, color, marker) in enumerate(styles):
        y = eta * np.sqrt(NU * x / U_INF)
        left.plot(u, 1e3 * y, color=color, label=f"x = {x} m")
        pick = slice(4 * k, None, 14)
        right.plot(u[pick], eta[pick], marker, color=color, label=f"x = {x} m")
    right.plot(u, eta, color=C.gray, lw=1, zorder=0)
    left.set(ylabel="height y [mm]", title="In millimetres: three profiles")
    right.set(
        ylabel=r"$\eta = y\sqrt{U_\infty/\nu x}$",
        title="In similarity units: one profile",
    )
    for ax in (left, right):
        ax.set(xlabel=r"$u/U_\infty$", ylim=(0, None))
        ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_pressure_gradient():
    """Falkner-Skan profiles from a favourable gradient to separation."""
    cases = [
        (1 / 3, C.aqua, "pressure falling, m = 1/3"),
        (0.0, C.blue, "constant pressure, m = 0"),
        (-0.06, C.orange, "pressure rising, m = -0.06"),
        (M_SEPARATION, C.red, "about to separate, m = -0.0904"),
    ]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    eta = np.linspace(0, 8, 300)
    for m, color, label in cases:
        _, sol = solve(m)
        _, u, shear = sol.sol(eta)
        left.plot(u, eta, color=color, label=label)
        right.plot(shear, eta, color=color)
    left.set(xlabel=r"$u/U_e$", ylabel=r"$\eta$", title="Velocity", ylim=(0, 8))
    right.set(xlabel=r"$\partial(u/U_e)/\partial\eta$", title="Slope of the profile")
    left.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_laminar_turbulent():
    """Thickness and wall friction of both kinds of layer against Re_x."""
    re = np.logspace(4, 7, 200)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), sharex=True)
    curves = [
        ("laminar (Blasius)", C.blue, 4.91 / re**0.5, 0.664 / re**0.5),
        ("turbulent (power law)", C.orange, 0.37 / re**0.2, 0.0592 / re**0.2),
    ]
    for k, (label, color, thickness, friction) in enumerate(curves):
        usual = re < 5e5 if k == 0 else re > 5e5
        for ax, curve in ((left, thickness), (right, friction)):
            ax.loglog(re, curve, ":", color=color, lw=1.5)
            ax.loglog(re[usual], curve[usual], color=color, lw=3, label=label)
            ax.axvline(5e5, color=C.gray, lw=1, ls="--")
    left.set(ylabel=r"$\delta/x$", title="Thickness")
    right.set(ylabel=r"local friction coefficient $C_f$", title="Wall friction")
    for ax in (left, right):
        ax.set_xlabel(r"$Re_x$")
    left.legend(loc="lower left", fontsize=10)
    left.yaxis.set_minor_formatter(NullFormatter())
    right.yaxis.set_minor_formatter(NullFormatter())
    fig.tight_layout()
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    shear, sol = solve()
    d99, d1, d2 = thicknesses(sol)
    print(f"Blasius: f''(0) = {shear:.5f}")
    print(f"delta_99 = {d99:.3f}, delta* = {d1:.4f}, theta = {d2:.4f}  [sqrt(nu x/U)]")
    figures = {
        "boundary_layer_growth.png": plot_growth(sol),
        "boundary_layer_similarity.png": plot_similarity(sol),
        "boundary_layer_pressure_gradient.png": plot_pressure_gradient(),
        "boundary_layer_laminar_turbulent.png": plot_laminar_turbulent(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
