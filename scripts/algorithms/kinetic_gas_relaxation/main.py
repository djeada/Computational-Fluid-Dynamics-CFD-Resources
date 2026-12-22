"""Follow a gas from colliding molecules to viscosity: averages, collisions and shear.

Molecules are counted in boxes of growing size to find where a density exists,
two beams of molecules collide at random until their velocities follow the
Maxwell-Boltzmann law, and a sheared gas shows how a small distortion of that law
becomes a viscous stress. The last figure solves the kinetic equation for a
decaying shear wave exactly and shows at which Knudsen number the
Navier-Stokes viscosity stops being the right answer.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx

sys.path.append(str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures
from _plotting import C, use_note_style

K_B = 1.380649e-23  # Boltzmann constant [J/K]
TEMPERATURE = 293.15  # [K]
PRESSURE = 101325.0  # [Pa]
DIAMETER = 0.37e-9  # hard-sphere diameter of a nitrogen molecule [m]
R_N2 = 296.8  # specific gas constant of nitrogen [J/(kg K)]
SEED = 3
# Largest k c_s tau for which a shear wave still decays with a single rate.
K_LIMIT = np.sqrt(np.pi / 2)


def number_density(pressure=PRESSURE, temperature=TEMPERATURE):
    """Molecules per cubic metre of an ideal gas."""
    return pressure / (K_B * temperature)


def mean_free_path(pressure=PRESSURE, temperature=TEMPERATURE, diameter=DIAMETER):
    """Mean distance between collisions of hard spheres [m]."""
    return K_B * temperature / (np.sqrt(2) * np.pi * diameter**2 * pressure)


def counted_density(sides, rng, flow_scale=1e-3, amplitude=0.5):
    """Density counted in nested cubes, divided by the density at their centre.

    The true density is 1 + amplitude * sin(2 pi x / flow_scale) and the cubes are
    centred on a crest. The molecules of an ideal gas are independent, so the
    number in each layer between two cubes is a Poisson random number.
    """
    phase = np.pi * sides / flow_scale
    mean = (1 + amplitude * np.sin(phase) / phase) / (1 + amplitude)
    expected = number_density() * sides**3 * mean
    layers = np.diff(expected, prepend=0.0)
    return np.cumsum(rng.poisson(layers)) / (number_density() * sides**3)


def two_beams(n, rng, speed=1.0, spread=0.35):
    """Velocities (n, 2): half the molecules go right and half go left."""
    v = spread * rng.standard_normal((n, 2))
    v[: n // 2, 0] += speed
    v[n // 2 :, 0] -= speed
    return v


def collide(v, dt, rng):
    """Let every molecule collide with probability dt with a random partner.

    The relative velocity of a colliding pair is turned by a random angle, which
    keeps the momentum and the kinetic energy of the pair.
    """
    order = rng.permutation(len(v))
    half = len(v) // 2
    a, b = order[:half], order[half : 2 * half]
    hit = rng.random(half) < dt
    a, b = a[hit], b[hit]
    centre, relative = 0.5 * (v[a] + v[b]), v[a] - v[b]
    angle = rng.uniform(0, 2 * np.pi, len(a))
    size = 0.5 * np.hypot(*relative.T)
    turned = size[:, None] * np.column_stack([np.cos(angle), np.sin(angle)])
    v[a], v[b] = centre + turned, centre - turned


def h_function(v, limit=4.0, bins=50):
    """Boltzmann's H = sum of f ln f over velocity cells."""
    edges = np.linspace(-limit, limit, bins + 1)
    f, _, _ = np.histogram2d(*v.T, bins=(edges, edges), density=True)
    cell = (edges[1] - edges[0]) ** 2
    f = f[f > 0]
    return np.sum(f * np.log(f)) * cell


def relax(n=400_000, end=12.0, dt=0.05, keep=(0.0, 1.0, 3.0, 12.0), seed=SEED):
    """Run the collisions; return times, H, stress difference, energy, snapshots."""
    rng = np.random.default_rng(seed)
    v = two_beams(n, rng)
    times = np.arange(round(end / dt) + 1) * dt
    h, anisotropy, energy, snapshots = [], [], [], {}
    for t in times:
        h.append(h_function(v))
        anisotropy.append(np.var(v[:, 0]) - np.var(v[:, 1]))
        energy.append(0.5 * np.mean(np.sum(v**2, axis=1)))
        for wanted in keep:
            if abs(t - wanted) < 0.5 * dt:
                snapshots[wanted] = v[:, 0].copy()
        collide(v, dt, rng)
    return times, np.array(h), np.array(anisotropy), np.array(energy), snapshots


def maxwellian_1d(xi, u=0.0, variance=1.0):
    """Distribution of one velocity component in equilibrium, with unit area."""
    return np.exp(-((xi - u) ** 2) / (2 * variance)) / np.sqrt(2 * np.pi * variance)


def sheared_distribution(vx, vy, shear):
    """First-order BGK solution in a shear flow; velocities in units of sqrt(RT).

    shear is tau du/dy. Molecules coming from above (vy < 0) carry extra vx.
    """
    return maxwellian_1d(vx) * maxwellian_1d(vy) * (1 - shear * vx * vy)


def shear_wave_rate(k_tau):
    """Decay rate times tau of a shear wave in the BGK gas, for K = k c_s tau.

    Inserting u = exp(iky - rate t) in the linear BGK equation gives
    K = sqrt(pi/2) erfcx(a / sqrt 2) with rate * tau = 1 - a K. There is no such
    solution beyond K_LIMIT.
    """

    def residual(a):
        return np.sqrt(np.pi / 2) * erfcx(a / np.sqrt(2)) - k_tau

    return 1 - k_tau * brentq(residual, 0.0, 2.0 / k_tau, xtol=1e-14, rtol=1e-14)


def three_velocity_rate(k_tau):
    """The same rate when vy takes only the values 0 and +-sqrt(3) c_s (D2Q9)."""

    # 1 = 2/(3 a') + (1/3) a' / (a'^2 + 3 K^2) with a' = 1 - rate * tau
    def residual(a):
        return a * (a**2 + 3 * k_tau**2) - (2 / 3) * (a**2 + 3 * k_tau**2) - a**2 / 3

    return 1 - brentq(residual, 2 / 3, 1.0)


def plot_knudsen():
    """Knudsen number against size at three pressures."""
    size = np.logspace(-10, 1, 200)
    fig, ax = plt.subplots(figsize=(9, 5))
    bands = [
        (1e-8, 1e-2, "Navier–Stokes", "#eef6ff"),
        (1e-2, 1e-1, "slip at walls", "#dcebfb"),
        (1e-1, 1e1, "Boltzmann equation", "#fdeee6"),
        (1e1, 1e4, "molecules hardly collide", "#fbdccd"),
    ]
    for low, high, name, color in bands:
        ax.axhspan(low, high, color=color, zorder=0)
        ax.text(16, np.sqrt(low * high), name, va="center", color=C.gray, fontsize=11)
    lines = [
        (101325.0, C.blue, "101 kPa (sea level)"),
        (1000.0, C.aqua, "1 kPa"),
        (0.1, C.violet, "0.1 Pa (vacuum chamber)"),
    ]
    for pressure, color, label in lines:
        ax.loglog(size, mean_free_path(pressure) / size, color=color, label=label)
    objects = [(5e-9, "disk head"), (1e-6, "micro-channel"), (5e-3, "pipe")]
    for length, label in objects:
        kn = mean_free_path() / length
        ax.plot(length, kn, "o", color=C.blue, ms=8)
        ax.annotate(label, (length, kn), (-8, -14), textcoords="offset points",
                    ha="right", color=C.ink, fontsize=11)  # fmt: skip
    ax.set(
        xlabel="size of the flow L [m]",
        ylabel=r"Knudsen number Kn = $\lambda/L$",
        title="Everyday flows contain many mean free paths",
        ylim=(1e-8, 1e4),
        xlim=(1e-10, 1e1),
    )
    ax.grid(False)
    ax.legend(loc="lower left", fontsize=10)
    return fig


def plot_averaging():
    """Density counted in boxes of growing size: noise, plateau, flow."""
    sides = np.logspace(-8.5, -2.8, 160)
    rng = np.random.default_rng(SEED)
    fig, ax = plt.subplots(figsize=(9, 4.6))
    ax.axvspan(0.3, 60, color="#eef6ff", zorder=0)
    for k in range(4):
        ax.semilogx(sides * 1e6, 1.5 * counted_density(sides, rng), lw=1.3,
                    color=C.blue, alpha=0.75,
                    label="counted molecules, 4 trials" if k == 0 else None)  # fmt: skip
    ax.axhline(1.5, color=C.orange, ls="--", lw=1.5, label="density at the point")
    ax.text(4.2, 2.6, "a density exists", ha="center", color=C.blue)
    ax.text(0.05, 2.75, "molecules\nshow", ha="center", va="top", color=C.gray)
    ax.text(500, 2.75, "the flow\nshows", ha="center", va="top", color=C.gray)
    ax.set(
        xlabel=r"side of the counting box [$\mu$m]",
        ylabel="density / mean density",
        title="Too small a box counts luck, too large a box averages the flow",
        ylim=(0, 3),
    )
    ax.legend(loc="lower center", fontsize=10)
    return fig


def plot_moments():
    """Area, position and width of f are density, velocity and temperature."""
    xi = np.linspace(-1100, 1300, 600)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    for u, t, color, label in (
        (0, 300, C.blue, "at rest, 300 K"),
        (100, 300, C.orange, "wind 100 m/s, 300 K"),
        (0, 600, C.aqua, "at rest, 600 K"),
    ):
        left.plot(xi, 1e3 * maxwellian_1d(xi, u, R_N2 * t), color=color, label=label)
    left.set(
        xlabel=r"molecular velocity $\xi_x$ [m/s]",
        ylabel=r"$f/\rho$ [$10^{-3}$ s/m]",
        title="Wind shifts f, heat widens it",
        ylim=(0, 2.1),
    )
    left.legend(loc="upper left", fontsize=10)
    v = np.linspace(-700, 900, 600)
    # The two beams of the note: 0.6 at 300 m/s and 0.4 at -200 m/s.
    right.plot(v, 1e3 * maxwellian_1d(v, 100, 60000), color=C.blue, label="equilibrium")
    for speed, share in ((300, 0.6), (-200, 0.4)):
        right.annotate("", (speed, 2.8 * share), (speed, 0),
                       arrowprops={"arrowstyle": "-|>", "color": C.orange, "lw": 3})  # fmt: skip
        right.text(
            speed, 2.8 * share + 0.06, f"{share:.0%}", ha="center", color=C.orange
        )
    right.plot([], [], color=C.orange, lw=3, label="two beams")
    right.axvline(100, color=C.gray, lw=1, ls="--")
    right.set(
        xlabel=r"molecular velocity $\xi_x$ [m/s]",
        title="Same density, velocity and pressure",
        ylim=(0, 2.1),
    )
    right.legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    return fig


def plot_relaxation(result):
    """Two beams become a Maxwellian while H falls."""
    times, h, anisotropy, _, snapshots = result
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    edges = np.linspace(-3.2, 3.2, 81)
    centres = 0.5 * (edges[1:] + edges[:-1])
    for (t, vx), color in zip(snapshots.items(), (C.orange, C.violet, C.aqua, C.blue)):
        f, _ = np.histogram(vx, bins=edges, density=True)
        left.plot(centres, f, color=color, label=f"t = {t:g}")
    variance = np.var(snapshots[12.0])
    left.plot(centres, maxwellian_1d(centres, 0, variance), "--", color=C.ink, lw=1.2,
              label="Maxwellian")  # fmt: skip
    left.set(
        xlabel=r"velocity $\xi_x$ [beam speeds]",
        ylabel="share of molecules",
        title="Collisions erase the two beams",
        ylim=(0, 0.85),
    )
    left.legend(loc="upper right", fontsize=10)
    right.plot(times, h - h[-1], color=C.blue, label=r"$H - H_{end}$")
    right.plot(
        times,
        anisotropy,
        color=C.orange,
        label=r"$\langle v_x^2\rangle-\langle v_y^2\rangle$",
    )
    right.plot(times, anisotropy[0] * np.exp(-times / 2), ":", color=C.ink, lw=1.5,
               label=r"$e^{-t/\tau}$ with $\tau = 2$")  # fmt: skip
    right.set(
        xlabel="collisions per molecule t",
        title="H only falls",
        ylim=(-0.03, 1.1),
    )
    right.legend(loc="upper right", fontsize=10)
    fig.tight_layout()
    return fig


def plot_shear(shear=0.3):
    """The distortion of f in a shear flow, and its share of momentum flux."""
    v = np.linspace(-3, 3, 241)
    vx, vy = np.meshgrid(v, v)
    f = sheared_distribution(vx, vy, shear)
    change = f - sheared_distribution(vx, vy, 0.0)
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.6))
    levels = np.linspace(0.01, 0.15, 6)
    left.contour(vx, vy, f, levels, colors=C.blue, linewidths=1.5)
    left.contour(
        vx, vy, f - change, levels, colors=C.gray, linewidths=1, linestyles="--"
    )
    left.set(title="Shear stretches the round Maxwellian")
    limit = np.abs(change).max()
    image = right.contourf(
        vx, vy, change, np.linspace(-limit, limit, 21), cmap="RdBu_r"
    )
    fig.colorbar(image, ax=right, label=r"$f - f^{eq}$", format="%.3f")
    right.text(1.9, -2.5, "fast molecules\nfrom above", ha="center", fontsize=10)
    right.text(-1.9, 2.3, "slow molecules\nfrom below", ha="center", fontsize=10)
    right.set(title="The change alone")
    for ax in (left, right):
        ax.set(xlabel=r"$v_x/\sqrt{RT}$", ylabel=r"$v_y/\sqrt{RT}$", aspect="equal")
        ax.grid(False)
    fig.tight_layout()
    return fig


def plot_shear_wave():
    """Decay rate of a shear wave relative to the Navier-Stokes rate."""
    k = np.logspace(-2, np.log10(0.999 * K_LIMIT), 150)
    exact = np.array([shear_wave_rate(x) for x in k]) / k**2
    three = np.array([three_velocity_rate(x) for x in k]) / k**2
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    ax.axhline(1, color=C.gray, ls="--", lw=1.3, label=r"Navier–Stokes, $\nu k^2$")
    ax.semilogx(k, exact, color=C.blue, label="BGK gas, all velocities")
    ax.semilogx(k, three, color=C.orange, label="three velocities (D2Q9)")
    ax.axvline(K_LIMIT, color=C.red, lw=1.2, ls=":")
    ax.text(K_LIMIT * 0.93, 1.08, "no single rate\nbeyond", ha="right", va="center",
            color=C.red, fontsize=10)  # fmt: skip
    ax.set(
        xlabel=r"$K = k\,c_s\tau \approx 3.9\,$ mean free path / wavelength",
        ylabel=r"decay rate / $\nu k^2$",
        title="Viscosity is a good idea only for small K",
        ylim=(0.2, 1.2),
        xlim=(1e-2, 2),
    )
    ax.legend(loc="lower left", fontsize=10)
    fig.tight_layout()
    return fig


def shear_stress(shear):
    """<vx vy> of the sheared distribution by quadrature; the theory is -shear."""
    second = quad(lambda s: s**2 * maxwellian_1d(s), -12, 12)[0]
    return -shear * second**2


def main(argv=None):
    args = create_parser(__doc__).parse_args(argv)
    use_note_style()
    print(f"n = {number_density():.3e} 1/m^3, mean free path {mean_free_path():.3e} m")
    result = relax()
    times, h, anisotropy, energy, _ = result
    print(f"H falls from {h[0]:.3f} to {h[-1]:.3f}; energy drift {np.ptp(energy):.1e}")
    fit = -1 / np.polyfit(times[:80], np.log(anisotropy[:80]), 1)[0]
    print(f"stress relaxation time {fit:.3f} collisions (theory 2)")
    for k in (0.1, 0.3, 1.0):
        print(
            f"K = {k}: rate/(nu k^2) = {shear_wave_rate(k) / k**2:.4f} (BGK gas), "
            f"{three_velocity_rate(k) / k**2:.4f} (three velocities)"
        )
    figures = {
        "knudsen_numbers.png": plot_knudsen(),
        "averaging_volume.png": plot_averaging(),
        "distribution_moments.png": plot_moments(),
        "collision_relaxation.png": plot_relaxation(result),
        "sheared_distribution.png": plot_shear(),
        "shear_wave_knudsen.png": plot_shear_wave(),
    }
    finish_figures(figures, output=args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
