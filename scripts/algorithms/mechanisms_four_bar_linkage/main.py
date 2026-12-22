"""Four-bar linkage and slider-crank kinematics by vector loop closure.

The four-bar position problem is solved in closed form with the Freudenstein
equation for the open and crossed assemblies; the velocity and acceleration
problems are the two linear 2 x 2 systems obtained by differentiating the loop
equation. The script draws the linkage at the ends of its swing with its coupler
curve, and plots the rocker angle, angular velocity and angular acceleration and
the transmission angle against the crank angle. It prints the Grashof
classification, the rocker swing, the quick-return time ratio and the extreme
transmission angles. Further figures show how the linkage fails when its crank
is made longer, compare the exact slider-crank piston acceleration with the
two-term approximation used in engine balancing, and compare three motion laws
for a cam follower.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

# Four-bar link lengths (m): ground O2-O4, crank O2-A, coupler A-B, rocker O4-B.
GROUND = 0.120
CRANK = 0.040
COUPLER = 0.110
ROCKER = 0.090
COUPLER_POINT = (0.070, np.radians(40.0))  # distance from A (m), angle from AB
CRANK_SPEED = 10.0  # omega_2 (rad/s), constant
N_ANGLES = 721  # crank angles over one revolution
MIN_TRANSMISSION_DEG = 40.0  # usual lower limit on the transmission angle

# Slider-crank (in-line): crank radius, connecting-rod length, speed.
SC_CRANK = 0.050  # r (m)
SC_ROD = 0.200  # l (m)
SC_RPM = 3000.0  # crank speed (rev/min)
SC_MASS = 0.5  # reciprocating mass per cylinder (kg)

# Cam: rise of the follower between two dwells.
CAM_LIFT = 0.010  # h (m)
CAM_RISE = np.pi / 2  # beta (rad)
CAM_RPM = 1500.0  # cam speed (rev/min)


def grashof_class(ground, crank, coupler, rocker):
    """Classify a four-bar by the Grashof condition and the position of the shortest link.

    Returns one of "crank-rocker", "double-crank", "double-rocker (Grashof)",
    "change-point" or "triple-rocker (non-Grashof)".
    """
    lengths = {"ground": ground, "crank": crank, "coupler": coupler, "rocker": rocker}
    ordered = sorted(lengths.values())
    s, p, q, long_ = ordered
    lhs, rhs = s + long_, p + q
    if np.isclose(lhs, rhs):
        return "change-point"
    if lhs > rhs:
        return "triple-rocker (non-Grashof)"
    shortest = min(lengths, key=lengths.get)
    if shortest == "ground":
        return "double-crank"
    if shortest == "coupler":
        return "double-rocker (Grashof)"
    return "crank-rocker"


def freudenstein_constants(a, b, c, d):
    """K1, K2, K3 of K1 cos(t4) - K2 cos(t2) + K3 = cos(t2 - t4)."""
    return d / a, d / c, (a**2 - b**2 + c**2 + d**2) / (2 * a * c)


def solve_position(theta2, a=CRANK, b=COUPLER, c=ROCKER, d=GROUND, branch=-1):
    """Coupler and rocker angles (rad) for crank angle(s) theta2.

    Solves the Freudenstein equation with the tangent half-angle substitution;
    branch = -1 gives the open assembly, +1 the crossed one. Returns
    (theta3, theta4); NaN where the linkage cannot be assembled.
    """
    theta2 = np.asarray(theta2, dtype=float)
    k1, k2, k3 = freudenstein_constants(a, b, c, d)
    big_a = np.cos(theta2) - k1 - k2 * np.cos(theta2) + k3
    big_b = -2.0 * np.sin(theta2)
    big_c = k1 - (k2 + 1.0) * np.cos(theta2) + k3
    disc = big_b**2 - 4.0 * big_a * big_c
    root = np.sqrt(np.where(disc >= 0, disc, np.nan))
    # tan(theta4/2) = (-B + branch root) / (2 A) = 2 C / (-B - branch root).
    # Near A = 0 one of the two forms is 0/0, so use the one without cancellation.
    plus, minus = -big_b + branch * root, -big_b - branch * root
    first = np.abs(plus) >= np.abs(minus)
    half = np.where(
        first, np.arctan2(plus, 2.0 * big_a), np.arctan2(2.0 * big_c, minus)
    )
    theta4 = np.angle(np.exp(2j * half))
    # Coupler angle from the loop: b e^{i t3} = d + c e^{i t4} - a e^{i t2}.
    vec = d + c * np.exp(1j * theta4) - a * np.exp(1j * theta2)
    theta3 = np.angle(vec)
    return theta3, theta4


def joint_positions(theta2, theta3, theta4, a=CRANK, b=COUPLER, d=GROUND):
    """Complex positions of O2, A, B, O4 and the coupler point P."""
    o2 = np.zeros_like(theta2, dtype=complex)
    pa = a * np.exp(1j * theta2)
    pb = pa + b * np.exp(1j * theta3)
    o4 = np.full_like(o2, d)
    dist, angle = COUPLER_POINT
    pp = pa + dist * np.exp(1j * (theta3 + angle))
    return o2, pa, pb, o4, pp


def solve_velocity(theta2, theta3, theta4, omega2, a=CRANK, b=COUPLER, c=ROCKER):
    """Coupler and rocker angular velocities from the differentiated loop.

    i a w2 e^{i t2} + i b w3 e^{i t3} - i c w4 e^{i t4} = 0, split into real
    and imaginary parts, is linear in (w3, w4).
    """
    omega3 = np.empty_like(theta2)
    omega4 = np.empty_like(theta2)
    for k, (t2, t3, t4) in enumerate(zip(theta2, theta3, theta4, strict=True)):
        matrix = np.array(
            [[-b * np.sin(t3), c * np.sin(t4)], [b * np.cos(t3), -c * np.cos(t4)]]
        )
        rhs = np.array([a * omega2 * np.sin(t2), -a * omega2 * np.cos(t2)])
        omega3[k], omega4[k] = np.linalg.solve(matrix, rhs)
    return omega3, omega4


def solve_acceleration(
    theta2, theta3, theta4, omega2, omega3, omega4, alpha2=0.0,
    a=CRANK, b=COUPLER, c=ROCKER,
):  # fmt: skip
    """Coupler and rocker angular accelerations from the twice-differentiated loop.

    a (i al2 - w2^2) e^{i t2} + b (i al3 - w3^2) e^{i t3}
    - c (i al4 - w4^2) e^{i t4} = 0 is linear in (al3, al4).
    """
    alpha3 = np.empty_like(theta2)
    alpha4 = np.empty_like(theta2)
    for k in range(theta2.size):
        t2, t3, t4 = theta2[k], theta3[k], theta4[k]
        w3, w4 = omega3[k], omega4[k]
        known = (
            a * (1j * alpha2 - omega2**2) * np.exp(1j * t2)
            - b * w3**2 * np.exp(1j * t3)
            + c * w4**2 * np.exp(1j * t4)
        )
        matrix = np.array(
            [[-b * np.sin(t3), c * np.sin(t4)], [b * np.cos(t3), -c * np.cos(t4)]]
        )
        rhs = -np.array([known.real, known.imag])
        alpha3[k], alpha4[k] = np.linalg.solve(matrix, rhs)
    return alpha3, alpha4


def transmission_angle(theta3, theta4):
    """Interior angle mu at joint B between coupler and rocker (rad, 0..pi).

    The direction B -> A is theta3 + pi and B -> O4 is theta4 + pi, so mu is
    the magnitude of the wrapped difference theta3 - theta4.
    """
    return np.abs(np.angle(np.exp(1j * (theta3 - theta4))))


def transmission_angle_closed_form(theta2, a=CRANK, b=COUPLER, c=ROCKER, d=GROUND):
    """Angle mu between coupler and rocker from the law of cosines (rad, 0..pi)."""
    diag2 = a**2 + d**2 - 2 * a * d * np.cos(theta2)  # |A - O4|^2
    return np.arccos((b**2 + c**2 - diag2) / (2 * b * c))


def limit_positions(a=CRANK, b=COUPLER, c=ROCKER, d=GROUND):
    """Crank angles (rad) of the two toggle positions of a crank-rocker.

    Extended: crank and coupler in line, |O2 B| = a + b. Folded: |O2 B| = b - a.
    Returns (theta2_extended, theta2_folded, time_ratio).
    """
    beta1 = np.arccos(((a + b) ** 2 + d**2 - c**2) / (2 * (a + b) * d))
    beta2 = np.arccos(((b - a) ** 2 + d**2 - c**2) / (2 * (b - a) * d))
    forward = np.pi + beta2 - beta1  # crank rotation from extended to folded
    ratio = max(forward, 2 * np.pi - forward) / min(forward, 2 * np.pi - forward)
    return beta1, beta2 + np.pi, ratio


def slider_crank(theta, omega, r=SC_CRANK, l=SC_ROD):  # noqa: E741
    """Exact piston position, velocity and acceleration of an in-line slider-crank.

    x is measured from the crank centre; omega is constant.
    """
    s = np.sqrt(l**2 - (r * np.sin(theta)) ** 2)  # l cos(phi)
    x = r * np.cos(theta) + s
    dx = -r * np.sin(theta) - r**2 * np.sin(theta) * np.cos(theta) / s
    d2x = (
        -r * np.cos(theta)
        - r**2 * np.cos(2 * theta) / s
        - r**4 * np.sin(theta) ** 2 * np.cos(theta) ** 2 / s**3
    )
    return x, omega * dx, omega**2 * d2x


def slider_crank_approx(theta, omega, r=SC_CRANK, l=SC_ROD):  # noqa: E741
    """Two-term (first and second harmonic) approximation of velocity and acceleration."""
    lam = r / l
    v = -r * omega * (np.sin(theta) + 0.5 * lam * np.sin(2 * theta))
    acc = -r * omega**2 * (np.cos(theta) + lam * np.cos(2 * theta))
    return v, acc


def cam_motion(theta, law, lift=CAM_LIFT, rise=CAM_RISE):
    """Lift s and its first two derivatives by the cam angle for one rise.

    law is "harmonic", "cycloidal" or "3-4-5". Before the rise the follower
    dwells at 0, after it at `lift`.
    """
    theta = np.asarray(theta, dtype=float)
    x = np.clip(theta / rise, 0.0, 1.0)
    moving = (theta >= 0) & (theta <= rise)
    if law == "harmonic":
        s = 0.5 * (1 - np.cos(np.pi * x))
        ds = 0.5 * np.pi * np.sin(np.pi * x)
        dds = 0.5 * np.pi**2 * np.cos(np.pi * x)
    elif law == "cycloidal":
        s = x - np.sin(2 * np.pi * x) / (2 * np.pi)
        ds = 1 - np.cos(2 * np.pi * x)
        dds = 2 * np.pi * np.sin(2 * np.pi * x)
    elif law == "3-4-5":
        s = 10 * x**3 - 15 * x**4 + 6 * x**5
        ds = 30 * x**2 - 60 * x**3 + 30 * x**4
        dds = 60 * x - 180 * x**2 + 120 * x**3
    else:
        raise ValueError(f"unknown motion law {law!r}")
    return lift * s, lift * ds * moving / rise, lift * dds * moving / rise**2


def cam_pressure_angle(theta, law, prime_radius, offset=0.0):
    """Pressure angle (rad) of a translating roller follower."""
    s, ds, _ = cam_motion(theta, law)
    return np.arctan((ds - offset) / (s + np.sqrt(prime_radius**2 - offset**2)))


def analyse():
    """Kinematics of the four-bar over one crank revolution."""
    theta2 = np.linspace(0.0, 2 * np.pi, N_ANGLES)
    theta3, theta4 = solve_position(theta2)
    omega3, omega4 = solve_velocity(theta2, theta3, theta4, CRANK_SPEED)
    alpha3, alpha4 = solve_acceleration(
        theta2, theta3, theta4, CRANK_SPEED, omega3, omega4
    )
    return {
        "theta2": theta2,
        "theta3": theta3,
        "theta4": theta4,
        "omega3": omega3,
        "omega4": omega4,
        "alpha3": alpha3,
        "alpha4": alpha4,
        "mu": transmission_angle(theta3, theta4),
    }


def draw_links(ax, theta2, color, a=CRANK, b=COUPLER, c=ROCKER, d=GROUND, lw=3.5):
    """Crank, coupler and rocker at one crank angle, in millimetres."""
    t2 = np.array([theta2])
    t3, t4 = solve_position(t2, a, b, c, d)
    points = np.array([z[0] for z in joint_positions(t2, t3, t4, a, b, d)[:4]]) * 1e3
    ax.plot(points.real, points.imag, "-o", color=color, lw=lw, ms=7)
    return points


def draw_ground(ax, d=GROUND):
    """The two fixed pivots."""
    ax.plot([0, d * 1e3], [0, 0], "^", color=C.ink, ms=14, zorder=6)


def make_four_bar_figure(res):
    """Extreme positions with the coupler curve; rocker and transmission angle."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.2), width_ratios=[1, 1.15])
    _, pa, pb, _, pp = joint_positions(res["theta2"], res["theta3"], res["theta4"])
    ax.plot(pa.real * 1e3, pa.imag * 1e3, color=C.gray, lw=1, ls=":")
    ax.plot(pp.real * 1e3, pp.imag * 1e3, color=C.violet, label="a coupler point")
    out, back, _ = limit_positions()
    draw_links(ax, out, C.blue)
    draw_links(ax, back, C.orange)
    mid = draw_links(ax, np.pi / 2, C.light)
    t3, t4 = solve_position(np.array([np.pi / 2]))
    point = joint_positions(np.array([np.pi / 2]), t3, t4)[4][0] * 1e3
    ax.fill(
        [mid[1].real, mid[2].real, point.real],
        [mid[1].imag, mid[2].imag, point.imag],
        color=C.light,
        alpha=0.5,
    )
    ax.plot(point.real, point.imag, "o", color=C.violet, ms=8)
    ax.text(120, 97, "right end", color=C.blue, ha="center")
    ax.text(-18, -43, "left end", color=C.orange)
    draw_ground(ax)
    ax.set(
        xlim=(-55, 150),
        ylim=(-52, 130),
        aspect="equal",
        xlabel="x [mm]",
        ylabel="y [mm]",
        title="The crank turns, the rocker swings",
    )
    ax.legend(loc="upper right")
    deg = np.degrees(res["theta2"])
    bx.plot(deg, np.degrees(res["theta4"]), color=C.blue, label="rocker angle")
    bx.plot(deg, np.degrees(res["mu"]), color=C.aqua, label="transmission angle")
    for angle, color in ((out, C.blue), (back, C.orange)):
        t4 = solve_position(np.array([angle]))[1]
        bx.plot(np.degrees(angle), np.degrees(t4), "o", color=color, ms=9, zorder=5)
    bx.set(
        xlim=(0, 360),
        ylim=(30, 160),
        xticks=range(0, 361, 60),
        xlabel="crank angle [deg]",
        ylabel="angle [deg]",
        title="191° of crank one way, 169° back",
    )
    bx.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_motion(res):
    """Angular velocity and acceleration of the rocker over one revolution."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    deg = np.degrees(res["theta2"])
    for ax, key, name, unit in (
        (axes[0], "omega4", "Velocity", "angular velocity [rad/s]"),
        (axes[1], "alpha4", "Acceleration", r"angular acceleration [rad/s$^2$]"),
    ):
        ax.plot(deg, res[key], color=C.blue)
        ax.axhline(0, color=C.gray, lw=1)
        for toggle in limit_positions()[:2]:
            ax.axvline(np.degrees(toggle), color=C.orange, lw=1.2, ls=":")
        ax.set(xlabel="crank angle [deg]", ylabel=unit, xlim=(0, 360))
        ax.set_xticks(range(0, 361, 60))
        ax.set_title(f"{name} of the rocker")
    fig.tight_layout()
    return fig


def plot_long_crank():
    """Transmission angle for longer and longer cranks; the last one gets stuck."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.9), width_ratios=[1.3, 1])
    theta2 = np.linspace(0, 2 * np.pi, 7201)
    for crank, color in ((0.040, C.blue), (0.070, C.aqua), (0.085, C.red)):
        diag2 = crank**2 + GROUND**2 - 2 * crank * GROUND * np.cos(theta2)
        cosine = (COUPLER**2 + ROCKER**2 - diag2) / (2 * COUPLER * ROCKER)
        mu = np.degrees(np.arccos(np.where(np.abs(cosine) <= 1, cosine, np.nan)))
        ax.plot(np.degrees(theta2), mu, color=color, label=f"{crank * 1e3:.0f} mm")
    ax.axhspan(40, 140, color=C.light, alpha=0.4, zorder=0)
    ax.set(
        xlim=(0, 360),
        ylim=(0, 185),
        xticks=range(0, 361, 60),
        xlabel="crank angle [deg]",
        ylabel="transmission angle [deg]",
        title="A crank of 85 mm cannot go round",
    )
    ax.legend(title="crank", loc="lower right", ncol=3)
    limit = stuck_angle(0.085)
    draw_links(bx, limit - 1e-6, C.red, a=0.085)
    draw_ground(bx)
    bx.text(-90, 45, "crank", color=C.red, ha="center")
    bx.text(30, 58, "coupler and rocker\nin line", color=C.red)
    bx.set(
        xlim=(-110, 145),
        ylim=(-40, 100),
        aspect="equal",
        xlabel="x [mm]",
        ylabel="y [mm]",
        title=f"Stuck at {np.degrees(limit):.0f}°",
    )
    fig.tight_layout()
    return fig


def stuck_angle(crank, b=COUPLER, c=ROCKER, d=GROUND):
    """Crank angle (rad) at which coupler and rocker are pulled straight."""
    return np.arccos((crank**2 + d**2 - (b + c) ** 2) / (2 * crank * d))


def engine_shaking_force(theta, omega):
    """Inertia force (N) of one cylinder, and of an in-line four, on the engine block.

    The cranks of the in-line four stand at 0, 180, 180 and 0 degrees.
    """
    single = -SC_MASS * slider_crank(theta, omega)[2]
    opposite = -SC_MASS * slider_crank(theta + np.pi, omega)[2]
    return single, 2 * single + 2 * opposite


def make_slider_crank_figure():
    """Piston acceleration and its parts; the force that shakes the engine."""
    omega = SC_RPM * 2 * np.pi / 60
    theta = np.linspace(0.0, 2 * np.pi, 721)
    _, _, acc = slider_crank(theta, omega)
    _, acc_ap = slider_crank_approx(theta, omega)
    deg = np.degrees(theta)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.6))
    ax.plot(deg, acc / 1e3, color=C.blue, label="exact")
    ax.plot(deg, acc_ap / 1e3, color=C.orange, ls="--", label="two terms")
    primary = -SC_CRANK * omega**2 * np.cos(theta)
    ax.plot(deg, primary / 1e3, color=C.gray, ls=":", label="first term")
    ax.set(
        ylim=(-7, 7),
        ylabel=r"acceleration [km/s$^2$]",
        title=f"The piston at {SC_RPM:.0f} rpm",
    )
    ax.legend(loc="upper right", ncol=3)
    single, four = engine_shaking_force(theta, omega)
    bx.plot(deg, single / 1e3, color=C.blue, label="one cylinder")
    bx.plot(deg, four / 1e3, color=C.orange, label="four in line")
    bx.set(
        ylim=(-4, 4.6),
        ylabel="force on the engine [kN]",
        title="Four in line shake twice as fast",
    )
    bx.legend(loc="upper right", ncol=2)
    for axis in (ax, bx):
        axis.set_xlabel("crank angle from top dead centre [deg]")
        axis.set_xlim(0, 360)
        axis.set_xticks(range(0, 361, 60))
        axis.axhline(0, color=C.gray, lw=1)
    fig.tight_layout()
    return fig


def plot_cam():
    """Lift and acceleration of three motion laws between two dwells."""
    omega = CAM_RPM * 2 * np.pi / 60
    theta = np.radians(np.linspace(-20, 110, 2601))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.5))
    for law, color in (
        ("harmonic", C.red),
        ("cycloidal", C.blue),
        ("3-4-5", C.aqua),
    ):
        lift, _, second = cam_motion(theta, law)
        ax.plot(np.degrees(theta), 1e3 * lift, color=color, label=law)
        bx.plot(np.degrees(theta), omega**2 * second, color=color, label=law)
    ax.set(
        ylim=(-0.5, 11),
        xlabel="cam angle [deg]",
        ylabel="lift [mm]",
        title="Three lifts that look alike",
    )
    bx.axhline(0, color=C.gray, lw=1)
    bx.set(
        ylim=(-700, 850),
        xlabel="cam angle [deg]",
        ylabel=r"acceleration [m/s$^2$]",
        title="The harmonic one starts with a jump",
    )
    for axis in (ax, bx):
        axis.set_xlim(-20, 110)
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    res = analyse()
    t2e, t2f, ratio = limit_positions()
    print(f"Grashof class: {grashof_class(GROUND, CRANK, COUPLER, ROCKER)}")
    print(
        f"rocker angle {np.degrees(np.nanmin(res['theta4'])):.2f} to "
        f"{np.degrees(np.nanmax(res['theta4'])):.2f} deg; toggle at crank "
        f"{np.degrees(t2e):.2f} and {np.degrees(t2f):.2f} deg; time ratio {ratio:.3f}"
    )
    print(
        f"transmission angle {np.degrees(res['mu'].min()):.2f} to "
        f"{np.degrees(res['mu'].max()):.2f} deg; peak |omega4| "
        f"{np.abs(res['omega4']).max():.3f} rad/s; peak |alpha4| "
        f"{np.abs(res['alpha4']).max():.2f} rad/s^2"
    )
    omega = SC_RPM * 2 * np.pi / 60
    _, v60, a60 = slider_crank(np.radians([60.0, 0.0]), omega)
    print(
        f"slider-crank at 60 deg: v = {v60[0]:.2f} m/s, a = {a60[0]:.0f} m/s^2; "
        f"at TDC a = {a60[1]:.0f} m/s^2"
    )
    single, four = engine_shaking_force(np.linspace(0, 2 * np.pi, 7201), omega)
    print(
        f"shaking force: one cylinder up to {np.abs(single).max():.0f} N, "
        f"in-line four up to {np.abs(four).max():.0f} N"
    )
    print(f"85 mm crank: stuck at {np.degrees(stuck_angle(0.085)):.1f} deg")
    angles = np.linspace(0, CAM_RISE, 90001)
    for law in ("harmonic", "cycloidal", "3-4-5"):
        _, first, second = cam_motion(angles, law)
        w = CAM_RPM * 2 * np.pi / 60
        pressure = np.degrees(cam_pressure_angle(angles, law, 0.030).max())
        print(
            f"cam, {law}: v = {w * first.max():.3f} m/s, "
            f"a = {w**2 * second.max():.1f} m/s^2, pressure angle {pressure:.1f} deg"
        )

    finish_figures(
        {
            "mechanisms_four_bar_linkage.png": make_four_bar_figure(res),
            "mechanisms_slider_crank.png": make_slider_crank_figure(),
            "four_bar_motion.png": plot_motion(res),
            "four_bar_long_crank.png": plot_long_crank(),
            "cam_motion_laws.png": plot_cam(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
