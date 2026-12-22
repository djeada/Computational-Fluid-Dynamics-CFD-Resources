"""Centrifugal pump curves, the system curve, NPSH, and basic fluid power figures.

A pump is described at its rated speed by a head curve H = H0 - A Q^2 and an
efficiency curve with its best-efficiency point (BEP) at Q_bep. The affinity
laws (Q ~ n, H ~ n^2, P ~ n^3) give the curves at other speeds. The system
curve is a static lift plus Darcy-Weisbach pipe and fitting losses,
H_sys = H_s + K Q^2. The script plots the head curves at four speeds with lines
of constant efficiency and the operating points, compares the shaft power
needed to reduce the flow by throttling a valve with that of reducing the
pump speed, and compares the net positive suction head available with the
NPSH the pump requires for cold and hot water. An impeller is drawn with its
outlet velocity triangle.

The fluid power part draws a hydraulic press to scale, and plots the stiffness
of a trapped column of oil and of air, the speed of a cylinder fed through a
throttle or a compensated valve, and the discharge of a gas-charged accumulator.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

G = 9.81  # gravitational acceleration (m/s^2)
P_ATM = 101_325.0  # pressure on the sump surface (Pa)

# Pump at its rated speed.
RATED_RPM = 1450.0  # n0 (rev/min)
SHUTOFF_HEAD = 40.0  # H0 (m)
HEAD_COEFF = 16_000.0  # A (s^2/m^5): H = H0 - A Q^2
Q_BEP = 0.025  # flow at best efficiency (m^3/s)
ETA_BEP = 0.78  # best efficiency
SPEEDS_RPM = (1450.0, 1300.0, 1150.0, 1000.0)
NPSHR_0 = 1.5  # NPSH required at zero flow, rated speed (m)
NPSHR_COEFF = 2_400.0  # NPSHr = NPSHR_0 + c Q^2 at rated speed (s^2/m^5)

# System: static lift plus a pipe with fittings.
STATIC_HEAD = 15.0  # H_s (m)
PIPE_LENGTH = 120.0  # (m)
PIPE_DIAMETER = 0.10  # (m)
FRICTION_FACTOR = 0.02  # Darcy f (fully rough turbulent, held constant)
MINOR_LOSS_SUM = 5.0  # sum of fitting loss coefficients
SUCTION_LIFT = 3.0  # pump centreline above the sump surface (m)
SUCTION_LOSS_COEFF = 1_600.0  # suction-line loss h = k Q^2 (s^2/m^5)

# Impeller that suits this pump.
IMPELLER = {"d1": 0.12, "d2": 0.30, "b2": 0.015, "beta2": np.radians(25)}  # m, rad

# Fluid power.
PRESS = {"pump": 0.020, "ram": 0.200, "force": 500.0}  # diameters (m), force (N)
OIL_DENSITY = 870.0  # (kg/m^3)
OIL_MODULUS = 1.5e9  # bulk modulus of mineral oil (Pa), typical value
GAMMA = 1.4  # ratio of specific heats of air
TRAPPED = {"bore": 0.050, "length": 0.200, "mass": 20.0}  # column of fluid (m, m, kg)
AIR_PRESSURE = 0.6e6  # absolute pressure of the trapped air (Pa)
SUPPLY = 15e6  # supply pressure of the throttled cylinder (Pa)
CYLINDER_BORE = 0.063  # (m)
THROTTLE = {"cd": 0.62, "diameter": 0.0020}  # orifice in the supply line (m)
ACCUMULATOR = {"v0": 10.0, "p0": 9e6, "p1": 10e6, "p2": 20e6}  # L, Pa absolute

# Water: temperature (deg C), density (kg/m^3), vapour pressure (Pa).
WATER = ((20.0, 998.2, 2_339.0), (80.0, 971.8, 47_390.0))


def system_coefficient(
    f=FRICTION_FACTOR, length=PIPE_LENGTH, d=PIPE_DIAMETER, k=MINOR_LOSS_SUM
):
    """K in h_f = K Q^2 from Darcy-Weisbach: (f L/D + sum K) 8 / (g pi^2 D^4)."""
    return (f * length / d + k) * 8.0 / (G * np.pi**2 * d**4)


def pump_head(q, rpm, h0=SHUTOFF_HEAD, a=HEAD_COEFF):
    """Head (m) at flow q (m^3/s) and speed rpm from the affinity laws.

    H_n(Q) = r^2 H_0(Q / r) with r = n / n0, which for H_0 = H0 - A Q^2 is
    r^2 H0 - A Q^2.
    """
    r = rpm / RATED_RPM
    return r**2 * h0 - a * np.asarray(q) ** 2


def pump_efficiency(q, rpm):
    """Efficiency at flow q and speed rpm: eta_0(Q / r), a parabola through the BEP."""
    x = np.asarray(q) / (rpm / RATED_RPM) / Q_BEP
    return np.clip(ETA_BEP * x * (2.0 - x), 0.0, None)


def system_head(q, k_sys, h_s=STATIC_HEAD):
    return h_s + k_sys * np.asarray(q) ** 2


def operating_point(rpm, k_sys, h_s=STATIC_HEAD):
    """Flow and head where the pump curve at rpm meets the system curve."""
    r = rpm / RATED_RPM
    q = np.sqrt(max(r**2 * SHUTOFF_HEAD - h_s, 0.0) / (HEAD_COEFF + k_sys))
    return q, system_head(q, k_sys, h_s)


def shaft_power(q, h, eta, rho=WATER[0][1]):
    """P = rho g Q H / eta (W)."""
    return rho * G * q * h / eta


def efficiency_map(q, h):
    """Efficiency of the pump at (Q, H), at whatever speed puts it there.

    Solves r^2 H0 - A Q^2 = H for r; returns (eta, r).
    """
    r = np.sqrt(np.clip((h + HEAD_COEFF * q**2) / SHUTOFF_HEAD, 1e-12, None))
    return pump_efficiency(q, r * RATED_RPM), r


def flow_reduction(k_sys, fractions):
    """Shaft power to deliver a fraction of the design flow by throttling or by speed.

    Throttling: the pump stays at rated speed and a valve adds head loss.
    Speed control: the speed is lowered until the unthrottled system curve
    passes through the reduced flow. Returns (q, P_throttle, P_speed, rpm).
    """
    q_design, _ = operating_point(RATED_RPM, k_sys)
    q = q_design * np.asarray(fractions)
    h_thr = pump_head(q, RATED_RPM)
    p_thr = shaft_power(q, h_thr, pump_efficiency(q, RATED_RPM))
    h_sys = system_head(q, k_sys)
    r = np.sqrt((h_sys + HEAD_COEFF * q**2) / SHUTOFF_HEAD)
    p_spd = shaft_power(q, h_sys, pump_efficiency(q, r * RATED_RPM))
    return q, p_thr, p_spd, r * RATED_RPM


def npsh_available(q, rho, p_vapour):
    """NPSHa = (p_atm - p_v)/(rho g) - z_lift - k_s Q^2 (m)."""
    return (
        (P_ATM - p_vapour) / (rho * G)
        - SUCTION_LIFT
        - SUCTION_LOSS_COEFF * np.asarray(q) ** 2
    )


def npsh_required(q, rpm=RATED_RPM):
    """NPSHr scaled by the affinity law for head: r^2 NPSHr_0(Q / r)."""
    r = rpm / RATED_RPM
    return r**2 * NPSHR_0 + NPSHR_COEFF * np.asarray(q) ** 2


def euler_head(q, rpm=RATED_RPM, impeller=None):
    """Outlet triangle without inlet whirl: (u2, c_r2, c_u2, Euler head)."""
    g = IMPELLER if impeller is None else impeller
    u2 = np.pi * g["d2"] * rpm / 60
    radial = q / (np.pi * g["d2"] * g["b2"])
    whirl = u2 - radial / np.tan(g["beta2"])
    return u2, radial, whirl, u2 * whirl / G


def orifice_flow(dp, area, cd=THROTTLE["cd"], rho=OIL_DENSITY):
    """Q = Cd A sqrt(2 dp / rho) (m^3/s)."""
    return cd * area * np.sqrt(2 * np.maximum(dp, 0) / rho)


def throttled_speed(load, supply=SUPPLY):
    """Extension speed (m/s) of the cylinder behind a plain throttle under a load (N)."""
    piston = np.pi * CYLINDER_BORE**2 / 4
    hole = np.pi * THROTTLE["diameter"] ** 2 / 4
    return orifice_flow(supply - np.asarray(load) / piston, hole) / piston


def fluid_spring(modulus):
    """Stiffness (N/m) and natural frequency (Hz) of the trapped column with its mass."""
    area = np.pi * TRAPPED["bore"] ** 2 / 4
    stiffness = modulus * area / TRAPPED["length"]
    return stiffness, np.sqrt(stiffness / TRAPPED["mass"]) / (2 * np.pi)


def air_spring_force(x):
    """Extra force (N) that pushes the trapped air in by x (m), adiabatic."""
    area = np.pi * TRAPPED["bore"] ** 2 / 4
    ratio = TRAPPED["length"] / (TRAPPED["length"] - np.asarray(x))
    return AIR_PRESSURE * area * (ratio**GAMMA - 1)


def accumulator_oil(p, n, data=None):
    """Oil (L) delivered when the gas expands from p2 to p with exponent n.

    The gas was charged slowly (isothermally) from (p0, V0) to p2.
    """
    d = ACCUMULATOR if data is None else data
    v2 = d["v0"] * d["p0"] / d["p2"]
    return v2 * ((d["p2"] / np.asarray(p)) ** (1 / n) - 1)


def make_figure(k_sys):
    """Pump curves with the system curve; shaft power for two ways to reduce the flow."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5))
    q_grid, h_grid = np.linspace(0, 0.055, 300), np.linspace(0, 45, 300)
    qq, hh = np.meshgrid(q_grid, h_grid)
    eta, r = efficiency_map(qq, hh)
    r_min = min(SPEEDS_RPM) / RATED_RPM
    eta = np.where((r <= 1.0) & (r >= r_min), eta, np.nan)
    lines = ax.contour(
        qq * 1e3, hh, eta, levels=[0.6, 0.7, 0.75], colors=C.gray, linewidths=0.8
    )
    ax.clabel(lines, fmt=lambda v: f"{100 * v:.0f}%", fontsize=10)
    for rpm in SPEEDS_RPM:
        q_max = np.sqrt((rpm / RATED_RPM) ** 2 * SHUTOFF_HEAD / HEAD_COEFF)
        q = np.linspace(0, q_max, 200)
        ax.plot(q * 1e3, pump_head(q, rpm), color=C.blue, lw=1.8)
        ax.text(0.6, pump_head(0, rpm) - 1.9, f"{rpm:.0f} rpm", color=C.blue, size=11)
        q_op, h_op = operating_point(rpm, k_sys)
        ax.plot(q_op * 1e3, h_op, "o", color=C.ink, ms=7, zorder=5)
    ax.plot(q_grid * 1e3, system_head(q_grid, k_sys), color=C.orange)
    ax.text(34.5, 41, "pipes", color=C.orange)
    ax.set(
        xlim=(0, 50),
        ylim=(0, 45),
        xlabel="flow [L/s]",
        ylabel="head [m]",
        title="The pump runs where the curves cross",
    )
    q, p_thr, p_spd, _ = flow_reduction(k_sys, np.linspace(0.5, 1.0, 51))
    bx.plot(q * 1e3, p_thr / 1e3, color=C.red, label="closing a valve")
    bx.plot(q * 1e3, p_spd / 1e3, color=C.blue, label="slowing the pump")
    cube = p_spd[-1] * (q / q[-1]) ** 3
    bx.plot(q * 1e3, cube / 1e3, color=C.gray, ls=":", label="cube law")
    bx.set(
        xlim=(12, 25.5),
        ylim=(0, 10.5),
        xlabel="flow delivered [L/s]",
        ylabel="shaft power [kW]",
        title="Less flow: slow the pump, do not choke it",
    )
    bx.legend(loc="lower right")
    fig.tight_layout()
    return fig


def plot_npsh(k_sys):
    """Net positive suction head against flow for cold and hot water."""
    fig, ax = plt.subplots(figsize=(9, 4.6))
    q = np.linspace(0, 0.045, 200)
    for (temp, rho, pv), color in zip(WATER, (C.blue, C.red), strict=True):
        available = npsh_available(q, rho, pv)
        ax.plot(q * 1e3, available, color=color, label=f"available, {temp:.0f} °C")
    ax.plot(q * 1e3, npsh_required(q), color=C.ink, ls="--", label="required")
    q_op, _ = operating_point(RATED_RPM, k_sys)
    ax.axvline(q_op * 1e3, color=C.gray, lw=1, ls=":")
    ax.text(q_op * 1e3 + 0.5, 0.3, "operating point", color=C.gray)
    ax.set(
        xlim=(0, 45),
        ylim=(0, 9),
        xlabel="flow [L/s]",
        ylabel="net positive suction head [m]",
        title="Hot water boils in the same pump",
    )
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def arrow(ax, start, end, color, lw=3):
    """Arrow from start to end in data coordinates."""
    props = {"arrowstyle": "-|>", "color": color, "lw": lw, "mutation_scale": 18}
    ax.annotate("", end, start, arrowprops=props | {"shrinkA": 0, "shrinkB": 0})


def plot_impeller():
    """Impeller with backward-curved blades, and its outlet velocity triangle."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5), width_ratios=[1, 1.35])
    r1, r2, beta = IMPELLER["d1"] / 2, IMPELLER["d2"] / 2, IMPELLER["beta2"]
    circ = np.linspace(0, 2 * np.pi, 400)
    for r, face in ((r2, C.light), (r1, "white")):
        ax.fill(1e3 * r * np.cos(circ), 1e3 * r * np.sin(circ), color=face, ec=C.gray)
    # Logarithmic spirals: constant angle beta to the tangent. The impeller turns
    # counter-clockwise, so the blades trail clockwise towards the rim.
    r = np.linspace(r1, r2, 80)
    wrap = np.log(r / r1) / np.tan(beta)
    tip = 1e3 * r2 * np.array([0.0, 1.0])
    for k in range(6):
        a = np.pi / 2 + wrap[-1] - wrap + k * np.pi / 3
        ax.plot(1e3 * r * np.cos(a), 1e3 * r * np.sin(a), color=C.ink, lw=3)
    u2, radial, whirl, _ = euler_head(Q_BEP)
    scale = 5.0  # mm per m/s
    left = np.array([-1.0, 0.0])
    up = np.array([0.0, 1.0])
    arrow(ax, tip, tip + scale * u2 * left, C.gray)
    arrow(ax, tip, tip + scale * (whirl * left + radial * up), C.blue)
    turn = np.radians(np.linspace(-65, -15, 40))
    path = 30 * np.array([np.cos(turn), np.sin(turn)])
    ax.plot(*path, color=C.ink, lw=1.6)
    arrow(ax, path[:, -3], path[:, -1], C.ink, lw=1.6)
    ax.set(xlim=(-165, 165), ylim=(-160, 185), aspect="equal")
    ax.set_title("Water leaves almost along the rim")
    ax.axis("off")

    arrow(bx, (0, 0), (-u2, 0), C.gray)
    arrow(bx, (0, 0), (-whirl, radial), C.blue)
    arrow(bx, (-u2, 0), (-whirl, radial), C.orange)
    bx.plot([-whirl, -whirl], [0, radial], color=C.ink, lw=1, ls=":")
    bx.text(-u2 / 2, -0.85, f"rim $u_2$ = {u2:.1f} m/s", color=C.gray, ha="center")
    bx.text(-8, 1.6, "water, seen from the ground $c_2$", color=C.blue, ha="center")
    bx.text(-22.5, 1.6, "seen from\nthe blade $w_2$", color=C.orange, ha="center")
    bx.set(
        xlim=(-26, 1),
        ylim=(-3, 5),
        aspect="equal",
        xlabel="along the rim [m/s]",
        ylabel="outwards [m/s]",
        title="The outlet triangle",
    )
    fig.tight_layout()
    return fig


def plot_press():
    """Hydraulic press drawn to scale, with its two forces."""
    fig, ax = plt.subplots(figsize=(9, 4.6))
    oil, steel = "#ffe2a8", C.light
    d1, d2 = PRESS["pump"] * 1e3, PRESS["ram"] * 1e3
    ax.fill_between([0, 330], 0, 25, color=oil)
    for x, d, top in ((0, d1, 100), (330 - d2, d2, 60)):
        ax.fill_between([x, x + d], 0, top, color=oil)
        ax.fill_between([x, x + d], top, top + 25, color=C.gray)
        ax.plot([x, x], [25 if x else 0, 150], color=C.ink, lw=2)
        ax.plot([x + d, x + d], [25 if not x else 0, 150], color=C.ink, lw=2)
    ax.plot([0, 330], [0, 0], color=C.ink, lw=2)
    ax.plot([d1, 330 - d2], [25, 25], color=C.ink, lw=2)
    ax.fill_between([330 - d2 + 80, 330 - 80], 85, 150, color=steel)
    big = PRESS["force"] * (d2 / d1) ** 2
    arrow(ax, (10, 185), (10, 127), C.blue)
    ax.text(20, 165, f"{PRESS['force']:.0f} N", color=C.blue)
    arrow(ax, (230, 152), (230, 215), C.orange, lw=7)
    ax.text(245, 180, f"{big / 1e3:.0f} kN", color=C.orange)
    pressure = PRESS["force"] / (np.pi * PRESS["pump"] ** 2 / 4)
    ax.text(77, 34, f"{pressure / 1e6:.2f} MPa", ha="center")
    ax.set(xlim=(-10, 345), ylim=(-6, 220), aspect="equal", xlabel="[mm]")
    ax.set_title("One pressure, two areas (sizes to scale)")
    ax.grid(False)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    fig.tight_layout()
    return fig


def plot_fluid_springs():
    """Force against compression: oil and air; speed against load: two valves."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8))
    x = np.linspace(0, 0.06, 200)
    ax.plot(x * 1e3, air_spring_force(x), color=C.blue, label="air at 0.6 MPa")
    stiffness, _ = fluid_spring(OIL_MODULUS)
    ax.plot([0, 1e3 * 800 / stiffness], [0, 800], color=C.orange, label="oil")
    at = brentq(lambda v: air_spring_force(v) - 500, 0, 0.1)
    ax.plot(at * 1e3, 500, "o", color=C.ink, zorder=5)
    ax.text(at * 1e3 + 1.5, 465, f"{at * 1e3:.0f} mm")
    ax.text(1.5, 500, f"{1e3 * 500 / stiffness:.2f} mm")
    ax.set(
        xlim=(-1, 60),
        ylim=(0, 800),
        xlabel="compression of a 200 mm column [mm]",
        ylabel="extra force on a 50 mm bore [N]",
        title="Oil is a wall, air is a cushion",
    )
    ax.legend(loc="lower right")
    piston = np.pi * CYLINDER_BORE**2 / 4
    load = np.linspace(0, SUPPLY * piston, 400)
    bx.plot(load / 1e3, 1e3 * throttled_speed(load), color=C.red, label="throttle")
    held = throttled_speed(0.5 * SUPPLY * piston) * 1e3
    limit = 0.9 * SUPPLY * piston / 1e3
    bx.plot([0, limit], [held, held], color=C.blue, label="compensated valve")
    bx.set(
        xlim=(0, 48),
        ylim=(0, 140),
        xlabel="load on the cylinder [kN]",
        ylabel="speed of the piston [mm/s]",
        title="Behind a throttle, load costs speed",
    )
    bx.legend(loc="upper right")
    fig.tight_layout()
    return fig


def plot_accumulator():
    """Oil delivered by the accumulator against pressure, slowly and quickly."""
    fig, ax = plt.subplots(figsize=(9, 4.4))
    p = np.linspace(ACCUMULATOR["p1"], ACCUMULATOR["p2"], 200)
    for n, color, text in ((1.0, C.blue, "slowly"), (GAMMA, C.orange, "quickly")):
        oil = accumulator_oil(p, n)
        ax.plot(oil, p / 1e6, color=color, label=f"{text}: {oil[0]:.1f} L")
        ax.plot(oil[0], p[0] / 1e6, "o", color=color)
    ax.set(
        xlim=(0, 5),
        ylim=(8, 21),
        xlabel="oil delivered [L]",
        ylabel="pressure [MPa]",
        title="In a hurry, a third of the oil stays inside",
    )
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)
    use_note_style()

    k_sys = system_coefficient()
    print(f"system curve: H = {STATIC_HEAD:g} + {k_sys:.0f} Q^2 (m, Q in m^3/s)")
    for rpm in SPEEDS_RPM:
        q, h = operating_point(rpm, k_sys)
        eta = pump_efficiency(q, rpm)
        print(
            f"{rpm:5.0f} rpm: Q = {q * 1e3:5.2f} L/s, H = {h:5.2f} m, "
            f"eta = {eta:.3f}, shaft power = {shaft_power(q, h, eta) / 1e3:5.2f} kW"
        )
    q, p_thr, p_spd, rpm = flow_reduction(k_sys, [0.7])
    print(
        f"70% flow ({q[0] * 1e3:.2f} L/s): throttling {p_thr[0] / 1e3:.2f} kW, "
        f"speed control {p_spd[0] / 1e3:.2f} kW at {rpm[0]:.0f} rpm"
    )
    q_op, _ = operating_point(RATED_RPM, k_sys)
    for temp, rho, pv in WATER:
        print(
            f"water at {temp:.0f} C: NPSHa = {npsh_available(q_op, rho, pv):.2f} m, "
            f"NPSHr = {npsh_required(q_op):.2f} m at the design flow"
        )

    u2, radial, whirl, head = euler_head(Q_BEP)
    print(
        f"impeller at {Q_BEP * 1e3:.0f} L/s: u2 = {u2:.2f}, c_r2 = {radial:.2f}, "
        f"c_u2 = {whirl:.2f} m/s, Euler head {head:.1f} m"
    )
    for name, modulus in (("oil", OIL_MODULUS), ("air", GAMMA * AIR_PRESSURE)):
        stiffness, frequency = fluid_spring(modulus)
        print(f"{name} spring: {stiffness:.3g} N/m, {frequency:.1f} Hz with 20 kg")
    for load in (0.0, 20e3, 40e3):
        speed = 1e3 * throttled_speed(load)
        print(f"throttled cylinder at {load / 1e3:.0f} kN: {speed:.1f} mm/s")

    finish_figures(
        {
            "hydraulics_pump_system_curve.png": make_figure(k_sys),
            "pump_npsh.png": plot_npsh(k_sys),
            "impeller_triangle.png": plot_impeller(),
            "hydraulic_press.png": plot_press(),
            "oil_and_air.png": plot_fluid_springs(),
            "accumulator.png": plot_accumulator(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
