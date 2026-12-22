"""Involute gear geometry: construction, a meshing pair and minimum tooth numbers.

An involute is traced by the end of a taut string unwound from the base circle.
The first figure draws that construction and a standard 20 deg full-depth spur
pinion and gear in mesh, with the line of action tangent to both base circles
and the path of contact cut from it by the two addendum circles; the contact
ratio is the length of that path divided by the base pitch. The second figure
shows a pinion with too few teeth and the smallest pinion that meshes with a
given gear without interference. The third draws the tooth force of a 15 kW
drive to scale and the bending stress at the tooth root against the module, and
the fourth a planetary gear with the velocities along its radius.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path as MplPath

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

MODULE = 4.0e-3  # m (m), metric module
PINION_TEETH = 20
GEAR_TEETH = 40
PRESSURE_ANGLE = np.radians(20.0)  # phi
ADDENDUM = 1.0  # addendum / module (full depth)
DEDENDUM = 1.25  # dedendum / module
PRESSURE_ANGLES_DEG = (14.5, 20.0, 25.0)

DRIVE_POWER = 15_000.0  # power through the drive of the note (W)
DRIVE_RPM = 1500.0  # pinion speed (rev/min)
DRIVE_TEETH = (20, 60)  # pinion and gear
DRIVE_WIDTH = 0.040  # face width (m)
LEWIS_Y = 0.322  # Lewis form factor of 20 full-depth teeth at 20 deg

PLANETARY = (24, 18, 60)  # teeth of sun, planets and ring
SUN_RPM = 3000.0  # speed of the sun with the ring held (rev/min)


def involute(alpha):
    """inv(alpha) = tan(alpha) - alpha."""
    return np.tan(alpha) - alpha


def involute_curve(rb, t):
    """Points of the involute of a circle of radius rb at roll angle t (rad)."""
    return rb * (np.cos(t) + t * np.sin(t)), rb * (np.sin(t) - t * np.cos(t))


def gear_geometry(n, m=MODULE, phi=PRESSURE_ANGLE):
    """Pitch, base, addendum and root radii of a standard spur gear."""
    r = m * n / 2
    return {
        "r": r,
        "rb": r * np.cos(phi),
        "ra": r + ADDENDUM * m,
        "rf": r - DEDENDUM * m,
    }


def half_tooth_angle(radius, n, phi=PRESSURE_ANGLE, m=MODULE):
    """Half the angular tooth thickness at a radius on the involute flank.

    psi(rho) = pi/(2N) + inv(phi) - inv(alpha), cos(alpha) = r_b / rho; the
    tooth is half the circular pitch thick on the pitch circle.
    """
    rb = gear_geometry(n, m, phi)["rb"]
    alpha = np.arccos(np.clip(rb / radius, -1.0, 1.0))
    return np.pi / (2 * n) + involute(phi) - involute(alpha)


def gear_outline(
    n,
    centre=(0.0, 0.0),
    rotation=0.0,
    m=MODULE,
    phi=PRESSURE_ANGLE,
    pts=30,
    internal=False,
):
    """Closed outline of a spur gear: involute flanks, tip arcs, radial lines and root arcs.

    Tooth k is centred at angle rotation + 2 pi k / N. Below the base circle
    the flank is continued as a radial line to the root circle (the fillet
    trochoid is not modelled). With `internal` the outline is the inner edge of
    a ring gear, whose tooth spaces have the shape of external teeth.
    """
    g = gear_geometry(n, m, phi)
    if internal:  # addendum points inwards, dedendum outwards
        g |= {"ra": g["r"] + DEDENDUM * m, "rf": g["r"] - ADDENDUM * m}
    rho = np.linspace(max(g["rb"], g["rf"]), g["ra"], pts)
    psi = half_tooth_angle(rho, n, phi, m)
    psi_base = half_tooth_angle(max(g["rb"], g["rf"]), n, phi, m)
    xs, ys = [], []
    for k in range(n):
        gam = rotation + 2 * np.pi * k / n
        right = (
            np.concatenate(([g["rf"]], rho)),
            np.concatenate(([gam - psi_base], gam - psi)),
        )
        tip = np.full(8, g["ra"]), np.linspace(gam - psi[-1], gam + psi[-1], 8)
        left = (
            np.concatenate((rho[::-1], [g["rf"]])),
            np.concatenate((gam + psi[::-1], [gam + psi_base])),
        )
        nxt = gam + 2 * np.pi / n
        root = np.full(8, g["rf"]), np.linspace(gam + psi_base, nxt - psi_base, 8)
        for rr, aa in (right, tip, left, root):
            xs.append(centre[0] + rr * np.cos(aa))
            ys.append(centre[1] + rr * np.sin(aa))
    return np.concatenate(xs), np.concatenate(ys)


def contact_ratio(n1, n2, m=MODULE, phi=PRESSURE_ANGLE):
    """Length of the path of contact and the transverse contact ratio.

    Z = sqrt(ra1^2 - rb1^2) + sqrt(ra2^2 - rb2^2) - C sin(phi), m_c = Z / (pi m cos(phi)).
    """
    g1, g2 = gear_geometry(n1, m, phi), gear_geometry(n2, m, phi)
    c = g1["r"] + g2["r"]
    z = (
        np.sqrt(g1["ra"] ** 2 - g1["rb"] ** 2)
        + np.sqrt(g2["ra"] ** 2 - g2["rb"] ** 2)
        - c * np.sin(phi)
    )
    return z, z / (np.pi * m * np.cos(phi))


def min_pinion_teeth(ratio, phi, k=ADDENDUM):
    """Smallest pinion without interference against a gear of ratio N_G/N_P (real number).

    N_P = 2k / ((1 + 2 m_G) sin^2 phi) (m_G + sqrt(m_G^2 + (1 + 2 m_G) sin^2 phi));
    ratio = inf gives the rack value 2k / sin^2 phi.
    """
    s2 = np.sin(phi) ** 2
    ratio = np.asarray(ratio, dtype=float)
    with np.errstate(invalid="ignore"):
        finite = (
            2
            * k
            / ((1 + 2 * ratio) * s2)
            * (ratio + np.sqrt(ratio**2 + (1 + 2 * ratio) * s2))
        )
    return np.where(np.isinf(ratio), 2 * k / s2, finite)


def tooth_forces(power=DRIVE_POWER, rpm=DRIVE_RPM, n=DRIVE_TEETH[0], m=MODULE):
    """Tangential, radial and total force (N) on a spur tooth, and the pitch-line speed (m/s)."""
    speed = np.pi * m * n * rpm / 60
    tangential = power / speed
    return (
        tangential,
        tangential * np.tan(PRESSURE_ANGLE),
        tangential / np.cos(PRESSURE_ANGLE),
        speed,
    )


def lewis_stress(tangential, width, m, form=LEWIS_Y, speed=None):
    """Bending stress (Pa) at the tooth root; with `speed` (m/s) Barth's factor is included."""
    factor = 1.0 if speed is None else (6.1 + speed) / 6.1
    return factor * tangential / (width * m * form)


def planetary_speeds(sun, ring, teeth=PLANETARY):
    """Speeds of carrier and planets for given speeds of sun and ring (Willis equation)."""
    n_sun, n_planet, n_ring = teeth
    carrier = (n_sun * sun + n_ring * ring) / (n_sun + n_ring)
    planet = carrier - (sun - carrier) * n_sun / n_planet
    return carrier, planet


def meshing_outlines(n1, n2, turn=0.0):
    """Outlines (m) of a pinion at the origin and its gear, turned by `turn` (rad)."""
    c = MODULE * (n1 + n2) / 2
    first = gear_outline(n1, rotation=turn)
    second = gear_outline(
        n2, centre=(c, 0.0), rotation=np.pi + np.pi / n2 - turn * n1 / n2
    )
    return np.array(first), np.array(second), c


def fill_gear(ax, outline, color, label=None):
    x, y = outline * 1e3
    ax.fill(x, y, color=color, alpha=0.2, lw=0)
    ax.plot(x, y, color=color, lw=1.6, label=label)


def arrow(ax, start, end, color, lw=2.6):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 16}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def make_figure():
    """The unwound string, and the pinion and gear in mesh."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.8))
    circ = np.linspace(0, 2 * np.pi, 800)
    ax.plot(np.cos(circ), np.sin(circ), color=C.gray, lw=1.6)
    x, y = involute_curve(1.0, np.linspace(0, np.radians(115), 200))
    ax.plot(x, y, color=C.blue, lw=3.5)
    for t in np.radians([30, 60, 90, 115]):
        px, py = involute_curve(1.0, t)
        ax.plot([np.cos(t), px], [np.sin(t), py], color=C.orange, lw=1.8)
        ax.plot(px, py, "o", color=C.orange, ms=6)
    ax.text(0, -0.1, "base circle", ha="center", color=C.gray)
    ax.text(0.15, 1.62, "string", ha="center", color=C.orange)
    ax.text(1.68, 0.75, "involute", color=C.blue)
    ax.set(xlim=(-1.2, 2.3), ylim=(-1.2, 2.3), aspect="equal")
    ax.set_title("The end of an unwound string")
    ax.axis("off")

    pinion, gear, c = meshing_outlines(PINION_TEETH, GEAR_TEETH)
    fill_gear(bx, pinion, C.blue)
    fill_gear(bx, gear, C.orange)
    g1, g2 = gear_geometry(PINION_TEETH), gear_geometry(GEAR_TEETH)
    for g, cx in ((g1, 0.0), (g2, c)):
        px, py = cx + g["rb"] * np.cos(circ), g["rb"] * np.sin(circ)
        bx.plot(px * 1e3, py * 1e3, color=C.gray, ls=":", lw=1.3)
    along = np.array([np.sin(PRESSURE_ANGLE), -np.cos(PRESSURE_ANGLE)])
    t1 = g1["rb"] * np.array([np.cos(PRESSURE_ANGLE), np.sin(PRESSURE_ANGLE)])
    t2 = np.array([c, 0]) - t1 * g2["rb"] / g1["rb"]
    line = np.array([t1 - 0.004 * along, t2]) * 1e3
    bx.plot(*line.T, color=C.ink, lw=1.2)
    start = t2 - along * np.sqrt(g2["ra"] ** 2 - g2["rb"] ** 2)
    end = t1 + along * np.sqrt(g1["ra"] ** 2 - g1["rb"] ** 2)
    bx.plot(*(np.array([start, end]) * 1e3).T, color=C.red, lw=4.5)
    bx.plot(g1["r"] * 1e3, 0, "o", color=C.ink, ms=8, zorder=5)
    bx.text(31.5, 12.6, "pinion", color=C.blue)
    bx.text(48, 12.6, "gear", color=C.orange)
    bx.set(xlim=(27, 55), ylim=(-14, 14), aspect="equal", xlabel="[mm]")
    bx.set_title("Teeth touch only on the red line")
    bx.grid(False)
    fig.tight_layout()
    return fig


def interference_position(n1, n2):
    """Pinion angle (rad) at which most gear points lie inside the pinion, and those points."""
    best = (0.0, np.empty((0, 2)))
    for turn in np.linspace(0, 2 * np.pi / n1, 61):
        pinion, gear, _ = meshing_outlines(n1, n2, turn)
        near = np.abs(gear[1]) < 0.02
        inside = MplPath(pinion.T).contains_points(gear[:, near].T, radius=-1e-6)
        if inside.sum() > len(best[1]):
            best = (turn, gear[:, near].T[inside])
    return best


def plot_interference():
    """A pinion with eight teeth collides with its gear; the smallest safe pinion."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.4), width_ratios=[1, 1.15])
    small, large = 8, 40
    turn, points = interference_position(small, large)
    pinion, gear, _ = meshing_outlines(small, large, turn)
    fill_gear(ax, pinion, C.blue)
    fill_gear(ax, gear, C.orange)
    ax.plot(*(points.T * 1e3), "o", color=C.red, ms=5)
    ax.text(-3, 0, "8 teeth", color=C.blue, ha="center")
    ax.text(29, -12.5, "40 teeth", color=C.orange, ha="center")
    ax.set(xlim=(-12, 34), ylim=(-23, 23), aspect="equal", xlabel="[mm]")
    ax.set_title("Red: gear metal inside pinion metal")
    ax.grid(False)
    ratios = np.linspace(1.0, 10.0, 901)
    for deg, color in zip(PRESSURE_ANGLES_DEG, (C.gray, C.blue, C.aqua), strict=True):
        phi = np.radians(deg)
        teeth = np.ceil(min_pinion_teeth(ratios, phi))
        bx.step(ratios, teeth, where="post", color=color)
        rack = np.ceil(min_pinion_teeth(np.inf, phi))
        bx.plot(10.6, rack, "o", color=color, clip_on=False)
        bx.text(5, np.ceil(min_pinion_teeth(5.0, phi)) + 1, f"{deg:g}°", color=color)
    bx.text(10.6, 34, "rack", ha="center", color=C.gray)
    bx.set(
        xlim=(1, 11),
        ylim=(0, 36),
        xticks=range(1, 11),
        xlabel="teeth of the gear / teeth of the pinion",
        ylabel="fewest teeth of the pinion",
        title="Larger pressure angle, smaller pinion",
    )
    fig.tight_layout()
    return fig


def plot_tooth_load():
    """Tooth force of the 15 kW drive to scale; root stress against the module."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.4), width_ratios=[1, 1.1])
    n1, n2 = DRIVE_TEETH
    pinion, gear, _ = meshing_outlines(n1, n2)
    fill_gear(ax, pinion, C.blue)
    fill_gear(ax, gear, C.gray)
    tangential, radial, total, speed = tooth_forces()
    r, k = MODULE * n1 / 2 * 1e3, 0.007  # mm, mm/N
    # force of the gear on the pinion, which drives counter-clockwise
    tip = np.array([r - k * radial, -k * tangential])
    arrow(ax, (r, 0), (r, tip[1]), C.orange)
    arrow(ax, (r, tip[1]), tip, C.orange)
    arrow(ax, (r, 0), tip, C.red, lw=3.2)
    ax.text(r + 6.5, 0.62 * tip[1], f"{tangential:.0f} N", color=C.orange)
    ax.text(r - 3, tip[1] - 2.2, f"{radial:.0f} N", color=C.orange, ha="center")
    ax.text(r - 6.5, 0.5 * tip[1], f"{total:.0f} N", color=C.red, ha="right")
    ax.set(xlim=(18, 58), ylim=(-22, 18), aspect="equal", xlabel="[mm]")
    ax.set_title("The gear pushes back on the pinion")
    ax.grid(False)
    modules = np.linspace(2, 8, 200) * 1e-3
    force, _, _, velocity = tooth_forces(m=modules)
    static = lewis_stress(force, 10 * modules, modules)
    dynamic = lewis_stress(force, 10 * modules, modules, speed=velocity)
    bx.semilogy(modules * 1e3, dynamic / 1e6, color=C.blue, label="moving")
    bx.semilogy(
        modules * 1e3, static / 1e6, color=C.orange, ls="--", label="at standstill"
    )
    at = lewis_stress(tangential, DRIVE_WIDTH, MODULE, speed=speed) / 1e6
    bx.plot(MODULE * 1e3, at, "o", color=C.ink, zorder=5)
    bx.text(4.15, at * 1.1, f"{at:.0f} MPa")
    bx.set(
        xlim=(2, 8),
        ylim=(4, 700),
        yticks=(10, 100),
        xlabel="module [mm] (width = 10 modules)",
        ylabel="bending stress at the root [MPa]",
        title="Slightly larger teeth, much less stress",
    )
    bx.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_planetary():
    """A planetary gear with a held ring, and the velocity along its radius."""
    n_sun, n_planet, n_ring = PLANETARY
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.8), width_ratios=[1, 1])
    unit = MODULE * 1e3
    fill_gear(ax, np.array(gear_outline(n_sun)), C.orange)
    orbit = MODULE * (n_sun + n_planet) / 2
    for beta in 2 * np.pi * np.arange(3) / 3:
        centre = orbit * np.array([np.cos(beta), np.sin(beta)])
        turn = beta + np.pi + np.pi / n_planet
        fill_gear(ax, np.array(gear_outline(n_planet, centre, turn)), C.aqua)
        ax.plot([0, centre[0] * 1e3], [0, centre[1] * 1e3], color=C.blue, lw=6)
        ax.plot(*(centre * 1e3), "o", color=C.blue, ms=9)
    ring = np.array(gear_outline(n_ring, rotation=np.pi / n_ring, internal=True)) * 1e3
    circ = np.linspace(0, 2 * np.pi, 400)
    rim = (n_ring / 2 + 4) * unit
    ax.fill(
        np.concatenate((rim * np.cos(circ), ring[0][::-1])),
        np.concatenate((rim * np.sin(circ), ring[1][::-1])),
        color=C.light,
    )
    ax.plot(*ring, color=C.gray, lw=1.2)
    ax.plot(0, 0, "o", color=C.blue, ms=9)
    ax.set(xlim=(-140, 140), ylim=(-140, 140), aspect="equal")
    ax.set_title("Sun, planets on their carrier, held ring")
    ax.axis("off")

    carrier, planet = planetary_speeds(SUN_RPM, 0.0)
    to_rad = 2 * np.pi / 60
    r_sun, r_pin, r_ring = (
        MODULE * n_sun / 2,
        orbit,
        MODULE * n_ring / 2,
    )
    radius = np.array([r_sun, r_ring])
    along_planet = to_rad * (carrier * r_pin + planet * (radius - r_pin))
    bx.plot([0, SUN_RPM * to_rad * r_sun], [0, r_sun * 1e3], color=C.orange)
    bx.plot(along_planet, radius * 1e3, color=C.aqua)
    bx.plot([0, carrier * to_rad * r_pin], [0, r_pin * 1e3], color=C.blue)
    for v, y, text, color in (
        (SUN_RPM * to_rad * r_sun, r_sun, "sun touches planet", C.orange),
        (carrier * to_rad * r_pin, r_pin, "planet's axle", C.blue),
        (0.0, r_ring, "planet touches ring", C.aqua),
    ):
        bx.plot(v, y * 1e3, "o", color=color, ms=9, zorder=5)
        bx.text(v + 0.5, y * 1e3 + 1.5, f"{text}: {v:.1f} m/s", color=color)
    bx.set(
        xlim=(0, 30),
        ylim=(0, 130),
        xlabel="velocity [m/s]",
        ylabel="distance from the centre [mm]",
        title="The axle moves half as fast as the sun's edge",
    )
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    g1, g2 = gear_geometry(PINION_TEETH), gear_geometry(GEAR_TEETH)
    z, ratio = contact_ratio(PINION_TEETH, GEAR_TEETH)
    print(
        f"pinion r = {g1['r'] * 1e3:.2f} mm, rb = {g1['rb'] * 1e3:.2f} mm; "
        f"gear r = {g2['r'] * 1e3:.2f} mm, rb = {g2['rb'] * 1e3:.2f} mm"
    )
    print(
        f"path of contact {z * 1e3:.2f} mm, base pitch {np.pi * MODULE * np.cos(PRESSURE_ANGLE) * 1e3:.2f} mm, contact ratio {ratio:.3f}"
    )
    for deg in PRESSURE_ANGLES_DEG:
        phi = np.radians(deg)
        print(
            f"phi = {deg:4.1f} deg: min pinion teeth 1:1 {min_pinion_teeth(1.0, phi):.2f}, "
            f"rack {min_pinion_teeth(np.inf, phi):.2f}"
        )

    tangential, radial, total, speed = tooth_forces()
    print(
        f"15 kW drive: v = {speed:.3f} m/s, Ft = {tangential:.0f} N, "
        f"Fr = {radial:.0f} N, F = {total:.0f} N, root stress "
        f"{lewis_stress(tangential, DRIVE_WIDTH, MODULE) / 1e6:.1f} MPa, with Barth's "
        f"factor {lewis_stress(tangential, DRIVE_WIDTH, MODULE, speed=speed) / 1e6:.1f}"
    )
    carrier, planet = planetary_speeds(SUN_RPM, 0.0)
    print(
        f"planetary gear, ring held, sun {SUN_RPM:.0f} rpm: carrier {carrier:.1f} rpm, "
        f"planets {planet:.1f} rpm, ratio {SUN_RPM / carrier:.2f}"
    )

    finish_figures(
        {
            "gears_involute_profile.png": make_figure(),
            "gear_interference.png": plot_interference(),
            "tooth_load.png": plot_tooth_load(),
            "planetary_gear.png": plot_planetary(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
