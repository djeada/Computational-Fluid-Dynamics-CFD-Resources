"""Newton's law of viscosity in pictures: layers, spreading momentum, flow curves.

Four figures: three sliding layers with the shear stress between them; the start-up
of the flow between two plates, from the exact series solution; the stress of
Newtonian and non-Newtonian fluids against shear rate; and the viscosity of water
and air against temperature.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import BLUES, C, use_note_style  # noqa: E402

LAYERS = ["slow layer", "middle layer", "fast layer"]
VELOCITIES = [0, 5, 10]  # arbitrary units
LAYER_BOUNDARIES = [0, 1, 2, 3]  # layer positions, arbitrary units

GAP = 1.0e-3  # distance between the plates [m]
WALL_SPEED = 1.0  # speed of the upper plate [m/s]
NU_WATER = 1.0e-6  # kinematic viscosity of water at 20 C [m^2/s]

# tau = tau_0 + K * rate**n: (name, tau_0 [Pa], K [Pa s^n], n)
FLUIDS = [
    ("Newtonian", 0.0, 1.0, 1.0),
    ("shear-thinning", 0.0, 10.0, 0.5),
    ("shear-thickening", 0.0, 0.1, 1.5),
    ("Bingham plastic", 40.0, 0.5, 1.0),
]


def interface_gradients(velocities, boundaries):
    """Velocity gradient du/dy between the centres of adjacent layers."""
    centres = [(lo + hi) / 2 for lo, hi in zip(boundaries[:-1], boundaries[1:])]
    return [
        (velocities[i + 1] - velocities[i]) / (centres[i + 1] - centres[i])
        for i in range(len(velocities) - 1)
    ]


def couette_startup(y, t, gap=GAP, speed=WALL_SPEED, nu=NU_WATER, terms=200):
    """Velocity between plates at rest until t = 0, when the upper one starts to move.

    Exact solution of du/dt = nu d2u/dy2 with u(0) = 0, u(gap) = speed: the final
    straight line plus a Fourier series that decays.
    """
    s = np.asarray(y) / gap
    n = np.arange(1, terms + 1)[:, None]
    decay = np.exp(-((n * np.pi) ** 2) * nu * t / gap**2)
    waves = (-1.0) ** n / n * np.sin(n * np.pi * np.atleast_1d(s)) * decay
    return speed * (s + 2 / np.pi * waves.sum(axis=0))


def shear_stress(rate, yield_stress, consistency, exponent):
    """Herschel-Bulkley law, which contains the four fluids of FLUIDS [Pa]."""
    return yield_stress + consistency * np.asarray(rate) ** exponent


def water_viscosity(temperature):
    """Empirical fit for liquid water, T in kelvin; within 2.5% from 0 to 100 C [Pa s]."""
    return 2.414e-5 * 10 ** (247.8 / (np.asarray(temperature) - 140.0))


def air_viscosity(temperature):
    """Sutherland's law for air, T in kelvin [Pa s]."""
    T = np.asarray(temperature)
    return 1.716e-5 * (T / 273.0) ** 1.5 * (273.0 + 111.0) / (T + 111.0)


def draw_layers(layers=LAYERS, velocities=VELOCITIES, boundaries=LAYER_BOUNDARIES):
    """Draw layers as bars as long as their speed and return the figure."""
    fig, ax = plt.subplots(figsize=(8.5, 4.4))
    v_max = max(velocities)
    ax.fill_between([-0.6, v_max + 6], boundaries[0] - 0.18, boundaries[0], color=C.ink)
    for i, (layer, speed) in enumerate(zip(layers, velocities)):
        low, high = boundaries[i], boundaries[i + 1]
        mid = (low + high) / 2
        ax.barh(mid, speed, high - low - 0.04, color=BLUES(0.15 + 0.15 * i))
        if speed:
            ax.annotate(
                "", (speed, mid), (0, mid),
                arrowprops={"arrowstyle": "-|>", "color": BLUES(1.0), "lw": 2},
            )  # fmt: skip
        ax.text(speed + 0.3, mid, f"{layer}, u = {speed}", va="center", color=C.blue)
    for i, gradient in enumerate(interface_gradients(velocities, boundaries)):
        y = boundaries[i + 1]
        ax.plot([0, v_max], [y, y], "--", color=C.gray, lw=1)
        pairs = ((y + 0.13, 1.6, 0.4), (y - 0.13, 2.2, 3.4))
        for height, start, end in pairs:  # drag from below, push from above
            ax.annotate(
                "", (end, height), (start, height),
                arrowprops={"arrowstyle": "-|>", "color": C.orange, "lw": 2},
            )  # fmt: skip
        ax.text(
            v_max + 0.3, y, rf"$\Delta u/\Delta y$ = {gradient:g}", va="center",
            color=C.orange,
        )  # fmt: skip
    ax.set(
        xlim=(-0.3, v_max + 5),
        ylim=(boundaries[0] - 0.18, boundaries[-1] + 0.05),
        xlabel="speed [arbitrary units]",
        yticks=[],
        title="Each layer drags its neighbours towards its own speed",
    )
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    return fig


def plot_startup():
    """Velocity profiles of water while the moving plate's momentum diffuses down."""
    y = np.linspace(0, GAP, 300)
    fig, ax = plt.subplots(figsize=(8, 4.6))
    times = [0.005, 0.03, 0.12, 1.0]
    for t, shade in zip(times, (0.3, 0.5, 0.72, 1.0)):
        u = couette_startup(y, t)
        ax.plot(u, 1e3 * y, color=BLUES(shade), label=f"t = {t:g} s")
    ax.set(
        xlabel="speed u [m/s]",
        ylabel="height above the fixed plate y [mm]",
        title="Water between plates: the motion diffuses down in a second",
        xlim=(0, 1),
        ylim=(0, 1),
    )
    ax.legend(loc="lower right")
    return fig


def plot_flow_curves():
    """Stress and apparent viscosity against shear rate for four kinds of fluid."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    rate = np.linspace(0, 200, 400)
    logs = np.logspace(-1, 3, 200)
    colors = (C.blue, C.orange, C.aqua, C.violet)
    for (name, *law), color in zip(FLUIDS, colors):
        left.plot(rate, shear_stress(rate, *law), color=color, label=name)
        right.loglog(logs, shear_stress(logs, *law) / logs, color=color)
    left.set(
        xlabel=r"shear rate $\dot\gamma$ [1/s]",
        ylabel=r"shear stress $\tau$ [Pa]",
        title="Stress: straight only if Newtonian",
        ylim=(0, 290),
        xlim=(0, 200),
    )
    right.set(
        xlabel=r"shear rate $\dot\gamma$ [1/s]",
        ylabel=r"apparent viscosity $\tau/\dot\gamma$ [Pa s]",
        title="The slope from the origin",
    )
    left.legend(loc="upper left", fontsize=11)
    fig.tight_layout()
    return fig


def plot_temperature():
    """Viscosity of water and of air relative to its value at 20 C."""
    celsius = np.linspace(0, 100, 200)
    kelvin = celsius + 273.15
    fig, ax = plt.subplots(figsize=(8, 4.4))
    for law, color, name, spot in (
        (water_viscosity, C.blue, "water", (55, 0.62)),
        (air_viscosity, C.orange, "air", (80, 1.22)),
    ):
        ax.plot(celsius, law(kelvin) / law(293.15), color=color)
        ax.text(*spot, name, color=color, size=14)
    ax.set(
        xlabel="temperature [°C]",
        ylabel=r"$\mu/\mu_{20\,^\circ\mathrm{C}}$",
        title="Heating thins a liquid and thickens a gas",
        xlim=(0, 100),
        ylim=(0, 2),
    )
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    figures = {
        "velocity_layers_viscosity.png": draw_layers(),
        "couette_startup.png": plot_startup(),
        "flow_curves.png": plot_flow_curves(),
        "viscosity_temperature.png": plot_temperature(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
