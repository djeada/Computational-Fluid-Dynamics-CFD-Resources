"""Constraint diagram of a light business jet and first weight of an airliner.

Each performance requirement (takeoff ground run, sustained climb rate,
cruise at altitude, stall speed with landing flaps) gives the thrust-to-weight
ratio needed as a function of wing loading. The curves are referred to
sea-level static thrust and takeoff weight; the feasible region lies above
every thrust curve and to the left of the stall line, and the design point is
the lowest T/W inside it. A second panel plots the Breguet range against the
lift-to-drag ratio for three fuel fractions. A second figure closes the weight
balance of a 150-seat airliner by iteration and shows how the takeoff weight
runs away when the range is stretched.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow execution with `python main.py` from any working directory.
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from _common import create_parser, finish_figures  # noqa: E402
from _plotting import C, use_note_style  # noqa: E402

GRAVITY = 9.81  # (m/s^2)
RHO_SL = 1.225  # sea-level density (kg/m^3)

# Aerodynamics of the clean aircraft.
CD0 = 0.022  # zero-lift drag coefficient
ASPECT_RATIO = 8.0
OSWALD = 0.80  # span efficiency e
K_INDUCED = 1.0 / (np.pi * ASPECT_RATIO * OSWALD)  # k in C_D = C_D0 + k C_L^2

# Takeoff: ground run to lift-off on a dry runway at sea level.
GROUND_RUN = 900.0  # S_G (m)
CL_MAX_TO = 1.8  # maximum lift coefficient, takeoff flaps
CL_TO = 0.6  # lift coefficient during the ground run
CD_TO = 0.045  # drag coefficient during the ground run (flaps, gear)
MU_ROLL = 0.04  # rolling friction coefficient
LIFTOFF_FACTOR = 1.2  # V_LOF = 1.2 V_stall,TO

# Climb: sustained climb rate at sea level.
CLIMB_RATE = 12.0  # V_V (m/s), about 2400 ft/min
CLIMB_SPEED = 110.0  # V (m/s)

# Cruise at altitude.
CRUISE_SPEED = 210.0  # (m/s), about Mach 0.71 at 11 km
CRUISE_DENSITY = 0.3639  # density at 11 km in the standard atmosphere (kg/m^3)
CRUISE_WEIGHT_FRACTION = 0.95  # beta = W_cruise / W_TO
LAPSE_EXPONENT = 0.75  # thrust lapse alpha = sigma^m for a turbofan (assumed)

# Stall with landing flaps (approach speed requirement).
STALL_SPEED = 48.0  # V_s (m/s), about 93 kn
CL_MAX_LAND = 2.2  # maximum lift coefficient, landing flaps
LANDING_WEIGHT_FRACTION = 0.85  # W_land / W_TO

# Breguet range example.
BREGUET_SPEED = 230.0  # cruise speed (m/s)
TSFC = 1.6e-5  # thrust-specific fuel consumption c (kg/(N s)), 0.57 lb/(lbf h)
WEIGHT_RATIOS = (1.2, 1.35, 1.5)  # W_i / W_f

# Weight balance of a 150-seat airliner.
PAYLOAD = 15500.0  # crew and payload (kg)
RANGE = 5.0e6  # (m)
AIRLINER_LD = 17.0  # cruise lift-to-drag ratio
SEGMENTS = (0.970, 0.985, 0.995)  # takeoff, climb, landing weight ratios (Raymer)
RESERVE = 1.06  # reserves and trapped fuel
EMPTY_FIT = (1.02, -0.06)  # W_e/W_0 = A W_0^C, W_0 in pounds, jet transport (Raymer)
POUND = 0.45359237  # (kg)

WING_LOADING = np.linspace(500.0, 5000.0, 400)  # W/S grid (N/m^2)


def dynamic_pressure(rho, speed):
    return 0.5 * rho * speed**2


def takeoff_constraint(ws):
    """T/W for a ground run S_G, using the average force at V_LOF / sqrt(2)."""
    v_lof = LIFTOFF_FACTOR * np.sqrt(2.0 * ws / (RHO_SL * CL_MAX_TO))
    q = dynamic_pressure(RHO_SL, v_lof / np.sqrt(2.0))
    return (
        v_lof**2 / (2.0 * GRAVITY * GROUND_RUN)
        + q * CD_TO / ws
        + MU_ROLL * (1.0 - q * CL_TO / ws)
    )


def level_flight_tw(ws, q, n=1.0):
    """T/W in steady level flight at load factor n: q C_D0/(W/S) + k n^2 (W/S)/q."""
    return q * CD0 / ws + K_INDUCED * n**2 * ws / q


def climb_constraint(ws):
    """T/W for a sustained climb rate V_V at speed V at sea level."""
    q = dynamic_pressure(RHO_SL, CLIMB_SPEED)
    return CLIMB_RATE / CLIMB_SPEED + level_flight_tw(ws, q)


def cruise_constraint(ws):
    """Sea-level static T/W_TO that gives cruise thrust = drag at altitude."""
    beta = CRUISE_WEIGHT_FRACTION
    alpha = (CRUISE_DENSITY / RHO_SL) ** LAPSE_EXPONENT
    q = dynamic_pressure(CRUISE_DENSITY, CRUISE_SPEED)
    return beta / alpha * level_flight_tw(beta * ws, q)


def stall_wing_loading():
    """Largest takeoff W/S for which the landing stall speed is met."""
    return 0.5 * RHO_SL * STALL_SPEED**2 * CL_MAX_LAND / LANDING_WEIGHT_FRACTION


def design_point(ws=WING_LOADING):
    """Lowest required T/W within the feasible wing loadings."""
    envelope = np.max(
        [takeoff_constraint(ws), climb_constraint(ws), cruise_constraint(ws)], axis=0
    )
    feasible = ws <= stall_wing_loading()
    k = np.argmin(np.where(feasible, envelope, np.inf))
    return ws[k], envelope[k], envelope


def breguet_range(lift_to_drag, weight_ratio, speed=BREGUET_SPEED, tsfc=TSFC):
    """Breguet range R = V/(c g) (L/D) ln(W_i/W_f) in metres (c in kg/(N s))."""
    return speed / (tsfc * GRAVITY) * lift_to_drag * np.log(weight_ratio)


def fuel_fraction(distance=RANGE, lift_to_drag=AIRLINER_LD):
    """Fuel over takeoff weight for a simple cruise mission with reserves."""
    cruise = np.exp(
        -distance * TSFC * GRAVITY / (BREGUET_SPEED * np.asarray(lift_to_drag))
    )
    return RESERVE * (1.0 - np.prod(SEGMENTS) * cruise)


def empty_fraction(w0, factor=1.0):
    """Statistical empty weight over takeoff weight; w0 in kg."""
    a, c = EMPTY_FIT
    return factor * a * (np.asarray(w0) / POUND) ** c


def takeoff_weight(payload=PAYLOAD, fuel=None, empty_factor=1.0, guess=5.0e4):
    """Takeoff weight (kg) that closes the weight balance, and the iterates."""
    fuel = fuel_fraction() if fuel is None else fuel
    history = [guess]
    for _ in range(500):
        room = 1.0 - fuel - empty_fraction(history[-1], empty_factor)
        if room <= 0.0 or history[-1] > 1.0e8:
            raise ValueError("no takeoff weight closes this mission")
        history.append(payload / room)
        if abs(history[-1] / history[-2] - 1.0) < 1e-9:
            return history[-1], history
    raise ValueError("the weight iteration did not converge")


def make_figure():
    ws = WING_LOADING
    ws_stall = stall_wing_loading()
    ws_opt, tw_opt, envelope = design_point(ws)

    fig, axes = plt.subplots(
        1, 2, figsize=(12.5, 5.2), gridspec_kw=dict(width_ratios=[1.3, 1])
    )
    ax = axes[0]
    feasible = ws <= ws_stall
    ax.fill_between(
        ws[feasible] / 1e3, envelope[feasible], 0.6, color=C.aqua, alpha=0.12, lw=0
    )
    for func, color, name, at in (
        (takeoff_constraint, C.blue, f"take off in {GROUND_RUN:.0f} m", (3.9, 0.36)),
        (climb_constraint, C.aqua, f"climb {CLIMB_RATE:.0f} m/s", (4.1, 0.128)),
        (cruise_constraint, C.orange, f"cruise {CRUISE_SPEED:.0f} m/s", (1.25, 0.56)),
    ):
        ax.plot(ws / 1e3, func(ws), color=color)
        ha = "right" if color == C.blue else "left"
        ax.text(*at, name, color=color, ha=ha)
    ax.axvline(ws_stall / 1e3, color=C.red)
    ax.text(ws_stall / 1e3 + 0.05, 0.54, f"stall at {STALL_SPEED:.0f} m/s", color=C.red)
    ax.text(2.0, 0.45, "all four satisfied", ha="center")
    ax.plot(ws_opt / 1e3, tw_opt, "o", color=C.ink, ms=9)
    ax.annotate(
        f"least thrust\n{ws_opt:.0f} N/m², {tw_opt:.3f}",
        (ws_opt / 1e3, tw_opt),
        (1.45, 0.05),
        arrowprops=dict(arrowstyle="-", color=C.gray),
    )
    ax.set(xlim=(ws[0] / 1e3, ws[-1] / 1e3), ylim=(0.0, 0.6))
    ax.set_xlabel("wing loading $W/S$ [kN/m²]")
    ax.set_ylabel("thrust-to-weight ratio at takeoff")
    ax.set_title("Four demands leave one corner")

    ax = axes[1]
    ld = np.linspace(8.0, 24.0, 100)
    for ratio, color in zip(WEIGHT_RATIOS, (C.blue, C.orange, C.aqua), strict=True):
        label = f"$W_i/W_f$ = {ratio}"
        ax.plot(ld, breguet_range(ld, ratio) / 1e3, color=color, label=label)
    ax.set_xlabel("lift-to-drag ratio")
    ax.set_ylabel("range [km]")
    ax.set_title("Breguet range")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def make_weight_figure():
    """Closing the weight balance, and how it fails when the range grows."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.8))
    guess = np.linspace(20.0e3, 200.0e3, 300)
    left.plot(guess / 1e3, guess / 1e3, color=C.gray, lw=1.2)
    left.text(163, 148, "answer = guess", color=C.gray, ha="center", rotation=38)
    for distance, color in ((RANGE, C.blue), (9.0e6, C.orange)):
        fuel = fuel_fraction(distance)
        result = PAYLOAD / (1.0 - fuel - empty_fraction(guess))
        name = f"{distance / 1e3:.0f} km"
        left.plot(guess / 1e3, result / 1e3, color=color, label=name)
        w0 = takeoff_weight(fuel=fuel)[0] / 1e3
        left.plot(w0, w0, "o", color=color, ms=8)
        left.annotate(f"{w0:.0f} t", (w0, w0), (w0 + 4, w0 - 13), color=color)
    left.set(xlim=(20, 200), ylim=(20, 200))
    left.set(xlabel="guessed takeoff weight [t]", ylabel="resulting weight [t]")
    left.set_title("The weight must agree with itself")
    left.legend(loc="upper left")

    distances = np.linspace(1.0e6, 14.0e6, 261)
    for ld, color in ((15.0, C.orange), (AIRLINER_LD, C.blue), (19.0, C.aqua)):
        weights = []
        for distance in distances:
            try:
                weights.append(takeoff_weight(fuel=fuel_fraction(distance, ld))[0])
            except ValueError:
                weights.append(np.nan)
        right.plot(
            distances / 1e3,
            np.array(weights) / 1e3,
            color=color,
            label=f"$L/D$ = {ld:.0f}",
        )
    right.set(xlim=(1000, 14000), ylim=(0, 400))
    right.set(xlabel="range [km]", ylabel="takeoff weight [t]")
    right.set_title("Stretch the range and it runs away")
    right.legend(loc="upper left")
    fig.tight_layout()
    return fig


def main(argv=None):
    parser = create_parser(__doc__)
    args = parser.parse_args(argv)

    use_note_style()
    ws_opt, tw_opt, _ = design_point()
    print(f"k = {K_INDUCED:.4f}, stall-limited W/S = {stall_wing_loading():.0f} N/m^2")
    print(f"Design point: W/S = {ws_opt:.0f} N/m^2, T/W = {tw_opt:.3f}")
    for name, func in (
        ("takeoff", takeoff_constraint),
        ("climb", climb_constraint),
        ("cruise", cruise_constraint),
    ):
        print(f"  {name:8s} T/W at design W/S: {float(func(np.array(ws_opt))):.3f}")
    for ratio in WEIGHT_RATIOS:
        print(
            f"Breguet range at L/D = 18, W_i/W_f = {ratio}: "
            f"{breguet_range(18.0, ratio) / 1e3:.0f} km"
        )

    fuel = fuel_fraction()
    w0, history = takeoff_weight()
    more = takeoff_weight(payload=PAYLOAD + 1.0)[0] - w0
    print(
        f"Airliner: fuel fraction {fuel:.3f}, takeoff weight {w0:.0f} kg after "
        f"{len(history) - 1} iterations, empty fraction {empty_fraction(w0):.3f}, "
        f"{more:.2f} kg more per kg of payload"
    )

    finish_figures(
        {
            "aircraft_design_constraint_diagram.png": make_figure(),
            "aircraft_takeoff_weight.png": make_weight_figure(),
        },
        output=args.output,
        show=not args.no_show,
    )


if __name__ == "__main__":
    main()
