"""Log-law and power-law wind profiles and velocity pressure over four terrains.

Mean wind speed in the neutral atmospheric surface layer follows the log law
U(z) = (u_* / kappa) ln(z / z_0). The script fixes U = 25 m/s at 10 m over
open country and, as a simple stand-in for a common wind above the surface
layer, gives every terrain the same mean speed at 300 m. It fits a power-law
exponent to each log profile between 10 and 200 m, and evaluates the mean
velocity pressure q = rho U^2 / 2 and a peak velocity pressure using the
turbulence intensity I_u = 1 / ln(z / z_0) and a peak factor of 3.5. It
prints the friction velocities, exponents and the base shear of a 100 m tall
building in each terrain. Two further figures show the net pressures on a hall
with typical coefficients, and the sway of a 180 m tower in gusts: its response
spectrum, its gust factor and a synthetic ten-minute record.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

KAPPA = 0.41  # von Karman constant (-)
RHO_AIR = 1.225  # air density (kg/m^3)
TERRAINS = {  # name: aerodynamic roughness length z_0 (m)
    "open sea": 0.0002,
    "open country": 0.03,
    "suburbs": 0.3,
    "city centre": 1.0,
}
U10_OPEN = 25.0  # mean speed at 10 m over open country (m/s)
Z_COMMON = 300.0  # height at which all terrains share the same mean speed (m)
PEAK_FACTOR = 3.5  # g_p in q_peak = q (1 + 2 g_p I_u)
FIT_RANGE = (10.0, 200.0)  # heights used to fit the power-law exponent (m)
Z_MIN, Z_MAX = 5.0, 300.0  # plotted heights (m)

# Building used for the base-shear comparison.
BUILDING_HEIGHT = 100.0  # H (m)
BUILDING_WIDTH = 30.0  # B (m)
BUILDING_CD = 1.3  # overall drag coefficient (-)

# Hall of the pressure figure; the coefficients are typical, not code values.
HALL_Q = 1.5  # reference velocity pressure (kPa)
HALL_CP = {"windward wall": 0.8, "roof edge": -2.0, "roof": -0.7, "leeward wall": -0.5}
HALL_CP_INTERNAL = 0.3  # magnitude of the internal coefficient (-)

# Square tower of the gust example (illustrative values).
TOWER_HEIGHT = 180.0  # m
TOWER_WIDTH = 30.0  # m
TOWER_DENSITY = 200.0  # mass per enclosed volume (kg/m^3)
TOWER_FREQUENCY = 0.2  # first natural frequency (Hz)
TOWER_DAMPING = 0.015  # total damping ratio (-)
TOWER_U_TOP = 35.0  # mean speed at the top (m/s)
TOWER_Z0 = 0.3  # suburban terrain (m)
LENGTH_SCALE = 150.0  # integral length scale of the gusts (m)
AVERAGING_TIME = 600.0  # s
SEED = 7


def log_law(z, u_star, z0, kappa=KAPPA):
    """Mean wind speed U(z) = (u_* / kappa) ln(z / z_0) in m/s."""
    return u_star / kappa * np.log(np.asarray(z, dtype=float) / z0)


def friction_velocity(u_ref, z_ref, z0, kappa=KAPPA):
    """u_* such that the log law gives u_ref at height z_ref."""
    return kappa * u_ref / np.log(z_ref / z0)


def power_law(z, u_ref, z_ref, alpha):
    """Power-law profile U(z) = U_ref (z / z_ref)^alpha."""
    return u_ref * (np.asarray(z, dtype=float) / z_ref) ** alpha


def fit_power_law(u_star, z0, z_range=FIT_RANGE, n=200):
    """Least-squares fit of ln U = ln U_10 + alpha ln(z / 10) to the log law.

    Uses n heights spaced geometrically over z_range; returns (alpha, U_10).
    """
    z = np.geomspace(*z_range, n)
    u = log_law(z, u_star, z0)
    alpha, intercept = np.polyfit(np.log(z / 10.0), np.log(u), 1)
    return alpha, np.exp(intercept)


def turbulence_intensity(z, z0):
    """Longitudinal turbulence intensity I_u = 1 / ln(z / z_0) (sigma_u ~ 2.5 u_*)."""
    return 1.0 / np.log(np.asarray(z, dtype=float) / z0)


def velocity_pressure(u, rho=RHO_AIR):
    """Mean velocity pressure q = rho U^2 / 2 in Pa."""
    return 0.5 * rho * np.asarray(u) ** 2


def peak_velocity_pressure(z, u, z0, g_p=PEAK_FACTOR, rho=RHO_AIR):
    """Peak velocity pressure q (1 + 2 g_p I_u), the linearised gust form."""
    return velocity_pressure(u, rho) * (1.0 + 2.0 * g_p * turbulence_intensity(z, z0))


def terrain_profiles(z):
    """Speed, mean and peak velocity pressure, u_* and alpha for each terrain."""
    u_star_open = friction_velocity(U10_OPEN, 10.0, TERRAINS["open country"])
    u_common = log_law(Z_COMMON, u_star_open, TERRAINS["open country"])
    out = {}
    for name, z0 in TERRAINS.items():
        u_star = friction_velocity(u_common, Z_COMMON, z0)
        u = log_law(z, u_star, z0)
        out[name] = {
            "z0": z0,
            "u_star": u_star,
            "u": u,
            "q": velocity_pressure(u),
            "q_peak": peak_velocity_pressure(z, u, z0),
            "power_fit": fit_power_law(u_star, z0),
            "u10": float(log_law(10.0, u_star, z0)),
        }
    return out


def base_shear(z0, u_star, height=BUILDING_HEIGHT, peak=False, n=400):
    """Integral of q C_D B over the height (N).

    The log law is used from z = max(1 m, 2 z_0) upward; the strip below that
    height, where the law does not apply, is taken as unloaded.
    """
    z = np.linspace(max(1.0, 2.0 * z0), height, n)
    u = log_law(z, u_star, z0)
    q = peak_velocity_pressure(z, u, z0) if peak else velocity_pressure(u)
    return np.trapezoid(q * BUILDING_CD * BUILDING_WIDTH, z)


def gust_spectrum(f, u=TOWER_U_TOP, length=LENGTH_SCALE):
    """Von Karman spectrum S_u / sigma_u^2 of the gusts (s); integrates to one."""
    n = np.asarray(f, dtype=float) * length / u
    return 4.0 * length / u / (1.0 + 70.8 * n**2) ** (5.0 / 6.0)


def admittance(f, area=TOWER_HEIGHT * TOWER_WIDTH, u=TOWER_U_TOP):
    """Squared aerodynamic admittance, Vickery's empirical formula.

    Gusts much smaller than the face do not strike all of it at once, so the
    total force follows fast fluctuations only in part.
    """
    ratio = 2.0 * np.asarray(f, dtype=float) * np.sqrt(area) / u
    return 1.0 / (1.0 + ratio ** (4.0 / 3.0)) ** 2


def magnification(f, f1=TOWER_FREQUENCY, zeta=TOWER_DAMPING):
    """Squared dynamic amplification of one mode."""
    r = np.asarray(f, dtype=float) / f1
    return 1.0 / ((1.0 - r**2) ** 2 + (2.0 * zeta * r) ** 2)


def peak_factor(rate, duration=AVERAGING_TIME):
    """Davenport's mean peak of a Gaussian process, in standard deviations."""
    root = np.sqrt(2.0 * np.log(rate * duration))
    return root + 0.5772 / root


def gust_factor(f1=TOWER_FREQUENCY, zeta=TOWER_DAMPING, with_admittance=True):
    """Gust factor of the tower and its parts: dict with I, B, R, g and G."""
    f = np.geomspace(1e-6, 100.0, 20001)
    chi2 = admittance if with_admittance else np.ones_like
    background = np.trapezoid(chi2(f) * gust_spectrum(f), f)
    resonant = (
        np.pi / (4.0 * zeta) * f1 * gust_spectrum(f1) * float(chi2(np.asarray(f1)))
    )
    intensity = float(turbulence_intensity(TOWER_HEIGHT, TOWER_Z0))
    g = peak_factor(f1)
    total = 1.0 + 2.0 * g * intensity * np.sqrt(background + resonant)
    return {"I": intensity, "B": background, "R": resonant, "g": g, "G": total}


def tower_loads(n=2001):
    """Mean base shear (N), base moment (N m), top sway (m) and accelerations (m/s^2).

    The first mode is taken as a straight line from the base to the top, and
    the acceleration is the resonant part of the gust response.
    """
    u_star = friction_velocity(TOWER_U_TOP, TOWER_HEIGHT, TOWER_Z0)
    z = np.linspace(1.0, TOWER_HEIGHT, n)
    load = velocity_pressure(log_law(z, u_star, TOWER_Z0)) * BUILDING_CD * TOWER_WIDTH
    shear, moment = np.trapezoid(load, z), np.trapezoid(load * z, z)
    line_mass = TOWER_DENSITY * TOWER_WIDTH**2
    omega2 = (2.0 * np.pi * TOWER_FREQUENCY) ** 2
    sway = moment / TOWER_HEIGHT / (line_mass * TOWER_HEIGHT / 3.0 * omega2)
    parts = gust_factor()
    rms = 2.0 * parts["I"] * np.sqrt(parts["R"]) * sway * omega2
    return {
        "shear": shear,
        "moment": moment,
        "sway": sway,
        "acceleration_rms": rms,
        "acceleration_peak": parts["g"] * rms,
    }


def sway_record(duration=AVERAGING_TIME, dt=0.1, seed=SEED):
    """Synthetic sway in units of the mean: (t, static response, dynamic response).

    The gusts are a sum of cosines with random phases; the steady response of
    the tower to each cosine is known exactly, so nothing is stepped in time.
    """
    rng = np.random.default_rng(seed)
    df = 1.0 / (4.0 * duration)
    f = df * (np.arange(int(2.0 / df)) + rng.uniform(0.0, 1.0, int(2.0 / df)))
    intensity = turbulence_intensity(TOWER_HEIGHT, TOWER_Z0)
    amplitude = 2.0 * intensity * np.sqrt(2.0 * admittance(f) * gust_spectrum(f) * df)
    phase = rng.uniform(0.0, 2.0 * np.pi, f.size)
    r = f / TOWER_FREQUENCY
    transfer = 1.0 / (1.0 - r**2 + 2j * TOWER_DAMPING * r)
    t = np.arange(0.0, duration, dt)
    static, dynamic = np.ones_like(t), np.ones_like(t)
    waves = amplitude * np.exp(1j * phase)
    for chunk in np.array_split(np.arange(f.size), 20):
        basis = np.exp(2j * np.pi * t[:, None] * f[chunk])
        static += (basis @ waves[chunk]).real
        dynamic += (basis @ (waves[chunk] * transfer[chunk])).real
    return t, static, dynamic


def make_figure(z, profiles):
    """Mean speed, mean velocity pressure and peak velocity pressure with height."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.4), sharey=True)
    colors = (C.blue, C.aqua, C.orange, C.violet)
    for (name, p), color in zip(profiles.items(), colors):
        alpha, u10_fit = p["power_fit"]
        axes[0].plot(p["u"], z, color=color)
        axes[0].plot(power_law(z, u10_fit, 10.0, alpha), z, "--", color=color, lw=1.2)
        axes[1].plot(p["q"] / 1e3, z, color=color)
        axes[2].plot(p["q_peak"] / 1e3, z, color=color, label=name)
    axes[0].set(xlabel="mean wind speed [m/s]", ylabel="height above ground [m]")
    axes[0].set_title("Rough ground slows the wind")
    axes[1].set(xlabel=r"mean velocity pressure $\frac{1}{2}\rho U^2$ [kPa]")
    axes[1].set_title("The mean pressure falls with it")
    axes[2].set(xlabel=r"peak velocity pressure $q\,(1 + 7I_u)$ [kPa]")
    axes[2].set_title("The gusts give most of it back")
    axes[2].legend(loc="upper left")
    for ax, right in zip(axes, (45, 1.05, 2.3)):
        ax.set(xlim=(0, right), ylim=(0, Z_MAX))
    fig.tight_layout()
    return fig


def net_pressure(internal):
    """Net pressure (kPa, positive inward) on each surface of the hall."""
    return {name: HALL_Q * (cp - internal) for name, cp in HALL_CP.items()}


def make_hall_figure():
    """Net pressures on a hall for internal overpressure and internal suction."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    props = {"arrowstyle": "-|>", "lw": 2, "mutation_scale": 14}
    props |= {"shrinkA": 0, "shrinkB": 0}
    faces = {  # sample points and the inward direction
        "windward wall": ([(0, y) for y in (1, 2.5, 4)], (1, 0)),
        "roof edge": ([(x, 5) for x in (0.6, 1.8)], (0, -1)),
        "roof": ([(x, 5) for x in (4, 6.5, 9, 11.5)], (0, -1)),
        "leeward wall": ([(12, y) for y in (1, 2.5, 4)], (-1, 0)),
    }
    labels = {
        "windward wall": (-0.3, 5.25, "right"),
        "roof edge": (0.0, 9.0, "left"),
        "roof": (7.7, 8.0, "center"),
        "leeward wall": (12.4, 5.25, "left"),
    }
    for ax, sign, title in zip(
        axes,
        (1, -1),
        ("Pressure inside lifts the roof", "Suction inside loads the wall"),
    ):
        ax.add_patch(Rectangle((0, 0), 12, 5, fc="#f3f3f3", ec=C.ink, lw=2.5))
        ax.text(6, 2.2, f"$C_{{p,i}} = {sign * HALL_CP_INTERNAL:+g}$", ha="center")
        net = net_pressure(sign * HALL_CP_INTERNAL)
        for name, (points, inward) in faces.items():
            color = C.blue if net[name] > 0 else C.red
            shift = np.abs(net[name]) * np.array(inward)
            for point in points:
                ends = (np.array(point), np.array(point) - shift)
                end, start = ends if net[name] > 0 else ends[::-1]
                ax.annotate("", end, start, arrowprops=props | {"color": color})
            x, y, ha = labels[name]
            ax.text(x, y, f"{net[name]:+.2f} kPa", color=color, ha=ha)
        ax.axhline(0, color=C.gray, lw=2)
        ax.annotate("", (-3.6, 7.5), (-6, 7.5), arrowprops=props | {"color": C.gray})
        ax.text(-4.8, 7.8, "wind", color=C.gray, ha="center")
        ax.set(xlim=(-6.4, 16), ylim=(-0.2, 10), aspect="equal", title=title)
        ax.axis("off")
    fig.tight_layout()
    return fig


def make_gust_figure():
    """Spectra of gust, force and sway, and a ten-minute record of the sway."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8), width_ratios=(1, 1.3))
    ax = axes[0]
    f = np.geomspace(1e-3, 1.0, 3000)
    gust = f * gust_spectrum(f)
    ax.semilogx(f, gust, color=C.gray, label="gusts at a point")
    ax.semilogx(f, gust * admittance(f), color=C.blue, label="force on the face")
    sway = gust * admittance(f) * magnification(f)
    ax.semilogx(f, sway, color=C.orange, label="sway")
    ax.text(0.27, 0.4, "resonance,\nup to 43", color=C.orange)
    ax.set(xlim=(1e-3, 1), ylim=(0, 0.48), xlabel="frequency [Hz]")
    ax.set(ylabel=r"$f\,S/\sigma_u^2$", title="A narrow peak at 0.2 Hz")
    ax.legend(loc="upper left", fontsize=11)

    ax = axes[1]
    t, static, dynamic = sway_record()
    ax.plot(t, dynamic, color=C.orange, lw=1, label="sway of the tower")
    ax.plot(t, static, color=C.blue, lw=1.5, label="without its inertia")
    ax.axhline(1, color=C.gray, lw=1.3)
    ax.axhline(gust_factor()["G"], color=C.ink, ls="--", lw=1.3)
    ax.text(5, gust_factor()["G"] + 0.05, f"gust factor {gust_factor()['G']:.2f}")
    ax.set(xlim=(0, 600), ylim=(0, 3.4), xlabel="time [s]", ylabel="sway / mean sway")
    ax.set_title("Ten minutes at the top (synthetic)")
    ax.legend(loc="upper right", fontsize=11, ncol=2)
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    z = np.linspace(Z_MIN, Z_MAX, 300)
    profiles = terrain_profiles(z)
    for name, p in profiles.items():
        f_mean = base_shear(p["z0"], p["u_star"])
        f_peak = base_shear(p["z0"], p["u_star"], peak=True)
        print(
            f"{name:13s} z0 = {p['z0']:<7g} u* = {p['u_star']:.2f} m/s, "
            f"U(10) = {p['u10']:.1f} m/s, U(100) = "
            f"{float(log_law(100.0, p['u_star'], p['z0'])):.1f} m/s, alpha = {p['power_fit'][0]:.3f}, "
            f"I_u(10) = {turbulence_intensity(10.0, p['z0']):.3f}, "
            f"base shear mean = {f_mean / 1e6:.2f} MN, peak-pressure envelope = "
            f"{f_peak / 1e6:.2f} MN"
        )

    for internal in (HALL_CP_INTERNAL, -HALL_CP_INTERNAL):
        text = ", ".join(f"{k} {v:+.2f}" for k, v in net_pressure(internal).items())
        print(f"hall, internal coefficient {internal:+g}: {text} kPa")
    parts, loads = gust_factor(), tower_loads()
    print("tower: " + ", ".join(f"{k} = {v:.3f}" for k, v in parts.items()))
    print(
        f"  half the damping: G = {gust_factor(zeta=TOWER_DAMPING / 2)['G']:.2f}, "
        f"without admittance: G = {gust_factor(with_admittance=False)['G']:.2f}"
    )
    print(
        f"  mean base shear {loads['shear'] / 1e6:.2f} MN, moment "
        f"{loads['moment'] / 1e6:.0f} MN m, top sway {loads['sway'] * 1e3:.0f} mm, "
        f"peak acceleration {loads['acceleration_peak']:.3f} m/s^2"
    )
    _, static, dynamic = sway_record()
    print(
        f"  synthetic record: std {dynamic.std():.3f} (theory "
        f"{2 * parts['I'] * np.sqrt(parts['B'] + parts['R']):.3f}), "
        f"peak {dynamic.max():.2f}, without inertia {static.max():.2f}"
    )

    use_note_style()
    finish_figures(
        {
            "fluid_loading_wind_profile.png": make_figure(z, profiles),
            "hall_pressures.png": make_hall_figure(),
            "gust_response.png": make_gust_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
