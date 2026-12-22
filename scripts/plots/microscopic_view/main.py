"""Show when a crowd of molecules can be treated as a continuous fluid.

Three figures: molecules next to the velocity field they add up to; the density
measured in boxes of growing size, which scatters when the box holds few molecules
and drifts when it is as large as the flow; and the response of a solid and a fluid
to a steady shear stress.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

K_B = 1.380649e-23  # Boltzmann constant [J/K]
PRESSURE = 101325.0  # [Pa]
TEMPERATURE = 293.15  # [K]
MOLECULE_DIAMETER = 3.7e-10  # effective collision diameter of air [m]

BOX_SIZE = 10.0  # side length of the molecule and field panels [arbitrary units]
N_MOLECULES = 150  # molecules drawn in the left panel
GRID_POINTS = 14  # arrows per direction in the right panel
THERMAL_SPEED = 3.0  # spread of the random velocities, in units of the flow speed
SEED = 0

FLOW_LENGTH = 1e-3  # distance over which the density of the example flow varies [m]
FLOW_AMPLITUDE = 0.3  # relative density variation of the example flow


def number_density(pressure=PRESSURE, temperature=TEMPERATURE):
    """Molecules per cubic metre of an ideal gas, n = p/(k_B T)."""
    return pressure / (K_B * temperature)


def mean_free_path(
    pressure=PRESSURE, temperature=TEMPERATURE, diameter=MOLECULE_DIAMETER
):
    """Average distance between collisions of hard spheres [m]."""
    n = number_density(pressure, temperature)
    return 1.0 / (np.sqrt(2) * np.pi * diameter**2 * n)


def molecule_positions(n=N_MOLECULES, box=BOX_SIZE, seed=SEED):
    """Return uniformly distributed random x and y positions in a square box."""
    rng = np.random.RandomState(seed)
    x = rng.rand(n) * box
    y = rng.rand(n) * box
    return x, y


def velocity(x, y):
    """Divergence-free example flow u = sin(y/2), v = cos(x/2)."""
    return np.sin(y / 2), np.cos(x / 2)


def continuum_field(n=GRID_POINTS, box=BOX_SIZE):
    """Return a grid and the example velocity field on it."""
    X, Y = np.meshgrid(np.linspace(0, box, n), np.linspace(0, box, n))
    return X, Y, *velocity(X, Y)


def box_average(box):
    """Mean of the example density 1 + a sin(x/l) over a box from 0 to L, exactly."""
    phase = np.asarray(box) / FLOW_LENGTH
    return 1 + FLOW_AMPLITUDE * 2 * np.sin(phase / 2) ** 2 / phase


def measured_density(box, rng):
    """Density found by counting molecules in cubes of side ``box`` [m], over n.

    Molecules of an ideal gas are placed independently, so the count is Poisson
    distributed; above a million molecules a normal distribution is as good.
    """
    mean = number_density() * np.asarray(box) ** 3
    expected = mean * box_average(box)
    normal = expected + np.sqrt(expected) * rng.standard_normal(expected.shape)
    count = np.where(expected < 1e6, rng.poisson(np.minimum(expected, 1e6)), normal)
    return count / mean


def plot_microscopic_view():
    """Molecules with their own velocities beside the average motion."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 5.4))
    x, y = molecule_positions()
    u, v = velocity(x, y)
    rng = np.random.default_rng(SEED)
    thermal = THERMAL_SPEED * rng.standard_normal((2, x.size))
    arrows = dict(angles="xy", scale_units="xy", headwidth=4)
    left.quiver(
        x, y, u + thermal[0], v + thermal[1], scale=5, color="#a8a8a8", width=0.003,
        **arrows,
    )  # fmt: skip
    left.plot(x, y, "o", ms=4.5, color=C.blue)
    left.set_title("Up close: molecules, flying every which way")
    X, Y, U, V = continuum_field()
    right.quiver(X, Y, U, V, scale=1.5, color=C.blue, width=0.004, **arrows)
    right.set_title("From afar: one velocity at every point")
    for ax in (left, right):
        ax.set(xlim=(-0.7, 10.7), ylim=(-0.7, 10.7), aspect="equal")
        ax.set(xticks=[], yticks=[])
        ax.grid(False)
    fig.tight_layout()
    return fig


def plot_density_averaging():
    """Density of air in cubes of growing size, from a few nanometres to millimetres."""
    rng = np.random.default_rng(SEED)
    box = np.logspace(-8.5, -1.8, 900)
    density = measured_density(box, rng)
    smooth = np.logspace(-8.5, -1.8, 600)
    local = box_average(smooth)
    spread = 1 / np.sqrt(number_density() * smooth**3)
    fig, ax = plt.subplots(figsize=(9, 4.6))
    ax.semilogx(box, density, ".", ms=4, color=C.blue, label="one counted box")
    ax.plot(smooth, local + spread, "--", color=C.orange, lw=1.5)
    ax.plot(
        smooth, local - spread, "--", color=C.orange, lw=1.5,
        label=r"expected scatter, $\pm 1/\sqrt{N}$",
    )  # fmt: skip
    ax.set(
        xlim=(box[0], box[-1]),
        ylim=(0, 2.2),
        xlabel="side of the box L [m]",
        ylabel="measured / local density",
        title="Between molecules and flow, density is well defined",
    )
    ax.text(5e-9, 2.02, "too few\nmolecules", color=C.gray, va="center")
    ax.text(3e-6, 1.28, "density at a point", color=C.gray, ha="center")
    ax.text(3e-3, 1.45, "box as large\nas the flow", color=C.gray, ha="center")
    ax.legend(loc="lower right")
    return fig


def plot_solid_fluid_shear():
    """Shear angle against time for an elastic solid and a viscous fluid."""
    time = np.linspace(0, 6, 200)
    on = (time > 1) & (time < 4)
    solid = np.where(on, 1.0, 0.0)
    fluid = np.clip(time - 1, 0, 3)
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(10.5, 4.2), gridspec_kw={"width_ratios": [1, 1.5]}
    )
    base = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]], float)
    for row, (name, color, tilts) in enumerate(
        [("solid", C.blue, (0.2, 0.2, 0.2)), ("fluid", C.orange, (0.2, 0.7, 1.2))]
    ):
        for k, tilt in enumerate(tilts):
            shape = base + np.outer(base[:, 1], [tilt, 0])
            left.plot(
                shape[:, 0], shape[:, 1] - 1.8 * row, color=color, alpha=(k + 1.5) / 4.5
            )
        tip = base[2] + [tilts[-1], -1.8 * row]
        left.annotate(
            "", tip + [0.55, 0], tip + [0.08, 0], arrowprops={"arrowstyle": "->"}
        )
        left.text(-0.12, 0.5 - 1.8 * row, name, color=color, ha="right", va="center")
        left.plot([-0.1, 2.4], [-1.8 * row] * 2, color=C.gray, lw=1)
        left.text(tip[0] + 0.3, tip[1] + 0.08, r"$\tau$", ha="center", size=14)
    left.set(xlim=(-0.8, 2.9), aspect="equal", title="The same push on both")
    left.axis("off")
    right.axvspan(1, 4, color=C.light, alpha=0.4, lw=0)
    right.plot(time, solid, color=C.blue)
    right.plot(time, fluid, color=C.orange)
    right.text(2.95, 0.72, "solid: a fixed angle", color=C.blue, ha="center")
    right.text(2.95, 2.35, "fluid: a fixed rate", color=C.orange, ha="right")
    right.text(1.08, 3.1, "stress applied", color=C.gray, va="center")
    right.set(
        xlabel="time [arbitrary units]",
        ylabel="shear angle [arbitrary units]",
        title="A solid stops and springs back",
        ylim=(-0.1, 3.4),
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()
    n = number_density()
    print(
        f"Air at 1 atm, 20 C: n = {n:.3e} per m^3, mean spacing {n ** (-1 / 3):.2e} m"
    )
    print(f"Mean free path = {mean_free_path():.2e} m")
    figures = {
        "microscopic_view.png": plot_microscopic_view(),
        "density_averaging.png": plot_density_averaging(),
        "solid_fluid_shear.png": plot_solid_fluid_shear(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
