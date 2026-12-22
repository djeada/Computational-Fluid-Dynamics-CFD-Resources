"""Numbers for setting up a RANS model: first cell, wall treatment, layers and inlet.

Computes the first cell height for a target y+ from a flat-plate friction estimate,
the wall shear stress that a linear gradient or a logarithmic wall function would
report for any y+, the stack of prism layers that covers a boundary layer, and the
decay of the prescribed inlet turbulence on its way to the body. The near-wall
reference profile is Spalding's fit of the law of the wall.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

KAPPA = 0.41  # von Karman constant
B_LOG = 5.0  # additive constant of the law of the wall

# Example: air over a car, scaled as a flat plate of the same length.
SPEED = 30.0  # [m/s]
LENGTH = 4.0  # [m]
NU = 1.5e-5  # [m^2/s]
GROWTH = 1.2  # ratio of neighbouring layer heights

# Coefficients of the SST model outside the boundary layer (its k-epsilon set).
BETA = 0.0828
BETA_STAR = 0.09
INLET_INTENSITY = 0.01
DISTANCE = 10.0  # from the inlet to the body [m]
VISCOSITY_RATIOS = (1.0, 10.0, 100.0)


def friction_coefficient(re_x):
    """Turbulent flat plate, 1/7-power fit, about 5e5 < Re_x < 1e7."""
    return 0.0576 * re_x ** (-0.2)


def boundary_layer_thickness(x, re_x):
    """Turbulent flat-plate thickness 0.37 x Re_x^(-1/5) [m]."""
    return 0.37 * x * re_x ** (-0.2)


def friction_velocity(speed=SPEED, length=LENGTH, nu=NU):
    """Friction velocity u_tau = U sqrt(C_f / 2) [m/s]."""
    return speed * np.sqrt(friction_coefficient(speed * length / nu) / 2)


def wall_distance(y_plus, speed=SPEED, length=LENGTH, nu=NU):
    """Distance from the wall at a given y+ [m]."""
    return y_plus * nu / friction_velocity(speed, length, nu)


def layers_to_cover(first_height, thickness, growth=GROWTH):
    """Smallest number of layers whose total height reaches ``thickness``."""
    n = np.log(1 + thickness * (growth - 1) / first_height) / np.log(growth)
    return int(np.ceil(n))


def spalding_y_plus(u_plus):
    """Spalding's single formula for the whole law of the wall."""
    a = KAPPA * u_plus
    return u_plus + np.exp(-KAPPA * B_LOG) * (np.expm1(a) - a - a**2 / 2 - a**3 / 6)


def spalding_u_plus(y_plus):
    """Invert Spalding's formula by bisection."""
    y_plus = np.atleast_1d(np.asarray(y_plus, dtype=float))
    low, high = np.zeros_like(y_plus), np.full_like(y_plus, 60.0)
    for _ in range(80):
        middle = 0.5 * (low + high)
        above = spalding_y_plus(middle) > y_plus
        high = np.where(above, middle, high)
        low = np.where(above, low, middle)
    return 0.5 * (low + high)


def linear_stress_ratio(y_plus):
    """tau reported by mu u_P / y_P, divided by the true wall stress: u+ / y+."""
    return spalding_u_plus(y_plus) / np.atleast_1d(y_plus)


def log_law_stress_ratio(y_plus):
    """tau reported by a logarithmic wall function, divided by the true stress.

    With s = u_tau(log law) / u_tau, the log law u+ / s = ln(s y+) / kappa + B is
    solved by Newton's method for t = ln(s y+). Below a few wall units it has no
    solution, and NaN is returned.
    """
    y_plus = np.atleast_1d(np.asarray(y_plus, dtype=float))
    target = spalding_u_plus(y_plus) * y_plus  # = e^t (t / kappa + B)
    t = np.log(y_plus) + 0.0
    for _ in range(100):
        value = np.exp(t) * (t / KAPPA + B_LOG)
        slope = value + np.exp(t) / KAPPA
        t = t - np.clip((value - target) / slope, -1, 1)
    ratio = np.exp(2 * t) / y_plus**2
    return np.where(y_plus >= 3, ratio, np.nan)


def inlet_values(speed, intensity, viscosity_ratio, nu=NU):
    """k [m^2/s^2], omega [1/s] and eddy viscosity [m^2/s] at an inlet."""
    k = 1.5 * (intensity * speed) ** 2
    nu_t = viscosity_ratio * nu
    return k, k / nu_t, nu_t


def freestream_decay(x, speed, k0, omega0):
    """Exact decay of k and omega without shear, d/dt = U d/dx."""
    growth = 1 + BETA * omega0 * np.asarray(x) / speed
    return k0 * growth ** (-BETA_STAR / BETA), omega0 / growth


def plot_wall_stress():
    """Which wall treatment tells the truth at which y+."""
    fig, ax = plt.subplots(figsize=(9, 4.9))
    y = np.logspace(-0.5, 3, 500)
    ax.axvspan(5, 30, color=C.light, alpha=0.5, lw=0)
    ax.text(12.2, 1.32, "buffer layer", color=C.gray, ha="center")
    ax.axhline(1, color=C.gray, lw=1)
    ax.semilogx(y, linear_stress_ratio(y), color=C.blue, label="linear gradient")
    ax.semilogx(
        y, log_law_stress_ratio(y), color=C.orange, label="log-law wall function"
    )
    ax.set(
        xlabel=r"$y^+$ of the first cell centre",
        ylabel="reported / true wall stress",
        title="Each wall treatment works only in its own layer",
        ylim=(0, 1.45),
        xlim=(0.4, 1000),
    )
    ax.legend(loc="lower left")
    return fig


def plot_layers():
    """Height of the layer stack for a resolved wall and for a wall function."""
    fig, ax = plt.subplots(figsize=(9, 4.7))
    delta = 1e3 * boundary_layer_thickness(LENGTH, SPEED * LENGTH / NU)
    for y_plus, color in ((1.0, C.blue), (50.0, C.orange)):
        h1 = 2e3 * wall_distance(y_plus)
        n = np.arange(1, 39)
        height = h1 * (GROWTH**n - 1) / (GROWTH - 1)
        label = f"first centre at y⁺ = {y_plus:g}"
        ax.semilogy(n, height, "o-", color=color, ms=4, label=label)
        cover = layers_to_cover(h1, delta)
        ax.plot(cover, height[cover - 1], "o", color=color, ms=11, mfc="none", mew=2)
        ax.text(cover + 0.6, height[cover - 1] * 0.45, f"{cover} layers", color=color)
    ax.axhline(delta, color=C.gray, lw=1.2)
    ax.text(1, 1.15 * delta, f"boundary layer, {delta:.0f} mm", color=C.gray, size=11)
    ax.set(
        xlabel="number of layers",
        ylabel="height of the stack [mm]",
        title="Resolving the wall costs twenty more layers",
        ylim=(0.02, 1000),
    )
    ax.legend(loc="lower right")
    return fig


def plot_decay():
    """The turbulence that arrives is not the turbulence that was prescribed."""
    fig, ax = plt.subplots(figsize=(9, 4.7))
    x = np.linspace(0, DISTANCE, 400)
    for ratio, color in zip(VISCOSITY_RATIOS, (C.red, C.orange, C.blue)):
        k0, omega0, _ = inlet_values(SPEED, INLET_INTENSITY, ratio)
        k, _ = freestream_decay(x, SPEED, k0, omega0)
        intensity = 100 * np.sqrt(2 * k / 3) / SPEED
        ax.plot(x, intensity, color=color, label=rf"$\nu_t/\nu$ = {ratio:g}")
    ax.set(
        xlabel="distance from the inlet [m]",
        ylabel="turbulence intensity [%]",
        title="A small eddy viscosity at the inlet dies on the way",
        ylim=(0, 1.08),
    )
    ax.legend(loc="upper right", title="at the inlet")
    return fig


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    re = SPEED * LENGTH / NU
    delta = boundary_layer_thickness(LENGTH, re)
    print(f"Re = {re:.2e}, C_f = {friction_coefficient(re):.5f}")
    print(f"u_tau = {friction_velocity():.3f} m/s, delta = {1e3 * delta:.1f} mm")
    for y_plus in (1.0, 50.0):
        h1 = 2 * wall_distance(y_plus)
        n = layers_to_cover(h1, delta)
        print(f"  y+ = {y_plus:g}: first cell {1e3 * h1:.4f} mm, {n} layers")
    for y_plus in (1, 5, 10, 11, 30, 100, 300):
        print(
            f"  y+ = {y_plus:3d}: u+ = {spalding_u_plus(y_plus)[0]:5.2f}, reported/true "
            f"stress: linear {linear_stress_ratio(y_plus)[0]:.3f}, "
            f"log law {log_law_stress_ratio(y_plus)[0]:.3f}"
        )
    for ratio in VISCOSITY_RATIOS:
        k0, omega0, _ = inlet_values(SPEED, INLET_INTENSITY, ratio)
        k, omega = freestream_decay(DISTANCE, SPEED, k0, omega0)
        intensity = 100 * np.sqrt(2 * k / 3) / SPEED
        print(
            f"  inlet nu_t/nu = {ratio:5g}: k = {k0:.3f}, omega = {omega0:.1f} 1/s; "
            f"after {DISTANCE:g} m Tu = {intensity:.3f}%, nu_t/nu = {k / omega / NU:.2f}"
        )
    figures = {
        "wall_stress_against_y_plus.png": plot_wall_stress(),
        "layer_stack.png": plot_layers(),
        "inlet_turbulence_decay.png": plot_decay(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
