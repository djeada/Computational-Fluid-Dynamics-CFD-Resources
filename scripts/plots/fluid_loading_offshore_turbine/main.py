"""Wind, wave and current loads on an offshore wind turbine, and their frequencies.

A turbine with a rotor of 126 m stands on a monopile in 30 m of water. The
script adds up the bending moment that wind, waves and current cause at the
seabed, once in operation and once in a storm with the rotor at rest. It then
compares the frequencies at which gusts, waves, the turning rotor and vortices
push with the first natural frequency of the tower. Dimensions, sea states and
coefficients are illustrative, of the size of a 5 MW machine.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon, Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402
from algorithms.fluid_loading_morison_wave_force.main import (  # noqa: E402
    airy_kinematics,
    morison_per_length,
    pile_force,
    wave_number,
)
from plots.fluid_loading_wave_spectra.main import jonswap  # noqa: E402
from plots.fluid_loading_wind_profile.main import (  # noqa: E402
    friction_velocity,
    gust_spectrum,
    log_law,
    magnification,
)

RHO_AIR, RHO_SEA = 1.225, 1025.0  # kg/m^3
ROTOR_DIAMETER = 126.0  # m
HUB_HEIGHT = 90.0  # above still water (m)
WATER_DEPTH = 30.0  # m
PILE_DIAMETER = 6.0  # below still water (m)
TOWER_DIAMETER = 5.0  # mean diameter above still water (m)
CD_TOWER, CD_PILE, CM_PILE = 0.7, 0.8, 2.0
SEA_ROUGHNESS = 0.0002  # z_0 (m)
CASES = {  # wind at the hub (m/s), rotor C_T on the swept area, wave H (m), T (s), current
    "operation": {
        "wind": 11.0,
        "ct": 0.8,
        "height": 2.0,
        "period": 6.0,
        "current": 0.5,
    },
    "storm": {
        "wind": 45.0,
        "ct": 0.015,
        "height": 12.0,
        "period": 12.0,
        "current": 1.0,
    },
}
FIRST_FREQUENCY = 0.28  # first bending mode of tower and pile (Hz)
DAMPING = 0.01  # damping ratio with the rotor at rest (-)
ROTOR_RPM = (6.9, 12.1)  # range of rotor speed (1/min)
STROUHAL = 0.2


def rotor_thrust(wind, ct):
    """Thrust (N), C_T times dynamic pressure times swept area."""
    return ct * 0.5 * RHO_AIR * wind**2 * np.pi * ROTOR_DIAMETER**2 / 4.0


def tower_load(z, wind):
    """Drag per unit height (N/m) on the tower at heights z above still water (m)."""
    u_star = friction_velocity(wind, HUB_HEIGHT, SEA_ROUGHNESS)
    speed = log_law(z, u_star, SEA_ROUGHNESS)
    return 0.5 * RHO_AIR * speed**2 * CD_TOWER * TOWER_DIAMETER


def seabed_loads(case):
    """Peak force (N) and seabed moment (N m) of each load, {name: (F, M)}.

    Waves and current are added without their interaction in the drag term.
    """
    thrust = rotor_thrust(case["wind"], case["ct"])
    z = np.linspace(1.0, HUB_HEIGHT, 400)
    drag = tower_load(z, case["wind"])
    phase = np.linspace(-np.pi, np.pi, 1441)
    _, _, wave, wave_moment = pile_force(
        phase,
        PILE_DIAMETER,
        WATER_DEPTH,
        case["height"],
        case["period"],
        CD_PILE,
        CM_PILE,
    )
    current = (
        0.5 * RHO_SEA * CD_PILE * PILE_DIAMETER * case["current"] ** 2 * WATER_DEPTH
    )
    return {
        "rotor": (thrust, thrust * (HUB_HEIGHT + WATER_DEPTH)),
        "tower": (np.trapezoid(drag, z), np.trapezoid(drag * (z + WATER_DEPTH), z)),
        "waves": (wave.max(), wave_moment.max()),
        "current": (current, current * WATER_DEPTH / 2.0),
    }


def make_load_figure():
    """The turbine with its storm loads to scale, and the moments at the seabed."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 6), width_ratios=(1, 1.25))
    ax = axes[0]
    storm = CASES["storm"]
    ax.add_patch(
        Rectangle((-90, -WATER_DEPTH), 180, WATER_DEPTH, fc="#e3f0fd", ec="none")
    )
    ax.plot([-90, 90], [-WATER_DEPTH] * 2, color=C.gray, lw=3)
    ax.plot([-90, 90], [0, 0], color=C.blue, lw=1.5)
    half = PILE_DIAMETER / 2
    ax.add_patch(
        Rectangle((-half, -WATER_DEPTH - 12), 2 * half, WATER_DEPTH + 12, fc=C.ink)
    )
    tower = [(-half, 0), (half, 0), (2, HUB_HEIGHT), (-2, HUB_HEIGHT)]
    ax.add_patch(Polygon(tower, fc=C.gray))
    for angle in (90, 210, 330):
        tip = 0.5 * ROTOR_DIAMETER * np.array([0.18 * np.cos(np.radians(angle)), 0])
        tip[1] = 0.5 * ROTOR_DIAMETER * np.sin(np.radians(angle))
        ax.plot(
            [-4, -4 + tip[0]], [HUB_HEIGHT, HUB_HEIGHT + tip[1]], color=C.gray, lw=3
        )
    props = {"arrowstyle": "-|>", "lw": 1.6, "mutation_scale": 11}
    props |= {"shrinkA": 0, "shrinkB": 0}
    for z in np.linspace(8, 82, 8):
        length = tower_load(z, storm["wind"]) / 1e3 * 7.0
        ax.annotate(
            "",
            (-half - 0.5, z),
            (-half - length, z),
            arrowprops=props | {"color": C.orange},
        )
    levels = np.linspace(-WATER_DEPTH + 2, 0, 7)
    phase = -np.pi / 2
    u, a = airy_kinematics(levels, phase, storm["height"], storm["period"], WATER_DEPTH)
    wave = sum(morison_per_length(u, a, PILE_DIAMETER, CD_PILE, CM_PILE))
    for z, load in zip(levels, wave):
        length = load / 1e3 * 0.5
        ax.annotate(
            "",
            (-half - 0.5, z),
            (-half - length, z),
            arrowprops=props | {"color": C.blue},
        )
    ax.text(
        -84,
        104,
        f"wind on the tower,\nat most {tower_load(82, 45) / 1e3:.1f} kN/m",
        color="#b54510",
    )
    ax.text(
        88,
        -20,
        f"waves, at most\n{wave.max() / 1e3:.0f} kN/m",
        color=C.blue,
        ha="right",
    )
    ax.set(xlim=(-90, 90), ylim=(-43, 157), ylabel="height above still water [m]")
    ax.set(xticks=[], title="Storm: the water pushes harder")
    ax.grid(visible=False)

    ax = axes[1]
    colors = {"rotor": C.orange, "tower": C.yellow, "waves": C.blue, "current": C.aqua}
    for row, (name, case) in enumerate(CASES.items()):
        left = 0.0
        for source, (_, moment) in seabed_loads(case).items():
            width = moment / 1e6
            label = source if row == 0 else None
            ax.barh(
                row, width, left=left, color=colors[source], height=0.5, label=label
            )
            if width > 6:
                ax.text(left + width / 2, row, f"{width:.0f}", ha="center", va="center")
            left += width
    ax.set(yticks=(0, 1), yticklabels=tuple(CASES), ylim=(1.6, -0.6))
    ax.set(xlabel="bending moment at the seabed [MN m]")
    ax.set_title("The same total from different sources")
    ax.legend(loc="center right", ncol=2, bbox_to_anchor=(1.0, 0.5))
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    return fig


def make_frequency_figure():
    """Spectra of wind and waves, rotor bands, and the response of the tower."""
    fig, axes = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    f = np.geomspace(2e-3, 2.0, 4000)
    ax = axes[0]
    wind = f * gust_spectrum(f, u=CASES["storm"]["wind"], length=150.0)
    height, period = CASES["storm"]["height"], CASES["storm"]["period"]
    omega = 2.0 * np.pi * f
    waves = omega * jonswap(omega, 3.3, hs=height / 1.86, tp=period)[0]
    variance = (height / 1.86) ** 2 / 16.0
    ax.semilogx(f, wind, color=C.orange, label="gusts")
    ax.semilogx(f, waves / variance, color=C.blue, label="storm waves")
    small = CASES["operation"]
    waves = (
        omega * jonswap(omega, 3.3, hs=small["height"] / 1.86, tp=small["period"])[0]
    )
    variance = (small["height"] / 1.86) ** 2 / 16.0
    ax.semilogx(f, waves / variance, color=C.aqua, label="everyday waves")
    ax.set(ylim=(0, 2.9), ylabel="share of the variance, $f\\,S/\\sigma^2$")
    ax.set_title("Where the loads push")
    ax.legend(loc="upper left")

    ax = axes[1]
    ax.loglog(f, np.sqrt(magnification(f, FIRST_FREQUENCY, DAMPING)), color=C.ink)
    ax.axhline(1, color=C.gray, lw=1, ls="--")
    ax.set(ylim=(1e-2, 100), xlabel="frequency [Hz]", ylabel="dynamic / static sway")
    ax.set_title("How the tower answers")
    for k, name in ((1, "one turn"), (3, "blade passing")):
        band = k * np.array(ROTOR_RPM) / 60.0
        for a in axes:
            a.axvspan(*band, color=C.violet, alpha=0.14, lw=0)
        axes[1].text(
            np.sqrt(band.prod()), 0.015, name, color=C.violet, ha="center", fontsize=10
        )
    for a in axes:
        a.axvline(FIRST_FREQUENCY, color=C.red, lw=1.5)
    axes[0].text(FIRST_FREQUENCY * 1.04, 2.6, "tower", color=C.red)
    ax.set_xlim(f[0], f[-1])
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    for name, case in CASES.items():
        loads = seabed_loads(case)
        wave = 2.0 * np.pi / wave_number(2.0 * np.pi / case["period"], WATER_DEPTH)
        print(f"{name}: wavelength {wave:.0f} m, D/L = {PILE_DIAMETER / wave:.3f}")
        for source, (force, moment) in loads.items():
            print(f"  {source:8s} {force / 1e6:6.3f} MN  {moment / 1e6:6.1f} MN m")
        total = sum(moment for _, moment in loads.values())
        print(f"  sum of the moments {total / 1e6:.0f} MN m")
    for wind in (7.0, 11.0):
        print(
            f"shedding from the tower at {wind:g} m/s: {STROUHAL * wind / TOWER_DIAMETER:.2f} Hz"
        )
    for f in (0.1, 1 / 12, 1 / 6, 0.25):
        gain = np.sqrt(magnification(f, FIRST_FREQUENCY, DAMPING))
        print(f"dynamic amplification at {f:.3f} Hz: {gain:.2f}")

    use_note_style()
    finish_figures(
        {
            "turbine_loads.png": make_load_figure(),
            "turbine_frequencies.png": make_frequency_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
